function [fig] = fcn_VSkel_plotPolytopes(polytopes,varargin)
% fcn_VSkel_plotPolytopes plots a set of polytopes given user-defined
% inputs
%
% FORMAT:
%
%       fig = fcn_VSkel_plotPolytopes(polytopes, ...
%           (LineSpec=lineSpec), (LineWidth=lineWidth), (Color=color), ...
%           (AxisLimits=axisLimits), (AxisStyle=axisStyle), ...
%           (FillInfo=fillInfo), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      input, in any order. Any option not given takes its default:
%      LineSpec '-', LineWidth 1, no Color (the LineSpec's color, or
%      MATLAB's next color), no AxisLimits or AxisStyle (MATLAB chooses),
%      FillInfo [0 0 0 0 0] (no fill), FigNum [] (a new figure; -1 is
%      fast mode, which plots into the current figure: see FIG_NUM below).
%
%      The older positional form still works, for existing callers; it
%      will be removed once no caller uses it:
%
% [FIG_HANDLE]=fcn_VSkel_plotPolytopes(POLYTOPES,FIG_NUM,LINE_SPEC,LINE_WIDTH, [(COLOR) and/or (AXIS_LIMITS) and/or (AXIS_STYLE) and/or (FILL_INFO)])
%
%      Old name -> new name: FIG_NUM -> FigNum, LINE_SPEC -> LineSpec,
%      LINE_WIDTH -> LineWidth, COLOR -> Color, AXIS_LIMITS -> AxisLimits,
%      AXIS_STYLE -> AxisStyle, FILL_INFO -> FillInfo.
%
%      How the two forms are told apart: the old form's trailing inputs are
%      found by their type (text is the axis style; 3 numbers a color, 4
%      axis limits, 5 fill info), so an arguments block cannot hold them.
%      Instead, the inputs after POLYTOPES are read from the first one that
%      is text equal to one of the option names above (in any letter case)
%      and from which the inputs come in name/value pairs, all with option
%      names: those are the Name=Value options. The inputs before it are
%      the old positional form. No old input can be such text (FIG_NUM and
%      the sizes are numbers, and no line spec or axis style is spelled like
%      an option name), so the forms cannot be confused. An input given
%      both ways (for example FIG_NUM and FigNum=...) is an error.
%
% returns:
% FIG: the handle of the figure the polytopes were plotted into, as
% specified (also when FIG_NUM is an axes handle: then it is the figure
% that holds those axes)
%
% with inputs:
% POLYTOPES: a 1-by-n seven field structure, where n <= number of polytopes
%   with fields:
%   vertices: a m+1-by-2 matrix of xy points with row1 = rowm+1, where m is
%     the number of the individual polytope vertices
%   xv: a 1-by-m vector of vertice x-coordinates
%   yv: a 1-by-m vector of vertice y-coordinates
%   distances: a 1-by-m vector of perimeter distances from one point to the
%     next point, distances(i) = distance from vertices(i) to vertices(i+1)
%   mean: average xy coordinate of the polytope
%   area: area of the polytope
%   max_radius: distance from the mean to the farthest vertex
%
% FIG_NUM (FigNum): where to plot. It may be
%   - empty (the default): plots into a new figure;
%   - a figure number or figure handle: plots into that figure, over
%     anything already in it;
%   - an axes handle: plots into those axes, over anything already in them;
%   - -1 (fast mode): skips the input checks and plots into the current
%     figure (making one if none is open). The function only plots, so
%     fast mode still plots; it is never an error.
%
% LINE_SPEC: a string, line specifications such as color, 'r', and line or
% point type, '--'
%
% LINE_WIDTH: width of the line to be plotted
% By default the axes will be determined by the plot function
%
% (optional inputs, in any order or in any combination)
%
% COLOR: a 1-by-3 vector to specify the RGB plot colors [Red Green Blue],
% where 0 <= Red,Green,Blue <= 1
%
% AXIS_LIMTS: a 1-by-4 vector to specify the start and end of the x and y
% axes, [xstart xend ystart yend]
%
% AXIS_STYLE: controls the style of the axis, such as square or equal
%
% FILL_INFO: a 1-by-5 vector to specify wether or not there is fill, the
% color of fill, and the opacity of the fill [Y/N, R, G, B, alpha]
%
%
% Examples:
%
%      % BASIC example: two squares, each a closed vertex matrix (the
%      % first row repeated at the end)
%      clear polytopes
%      polytopes(1).vertices = [0 0; 1 0; 1 1; 0 1; 0 0];
%      polytopes(2).vertices = [2 0; 3 0; 3 1; 2 1; 2 0];
%      polytopes(1).cost = 0.4; % fill opacity, used only with FILL_INFO
%      polytopes(2).cost = 0.8;
%      fig1 = fcn_VSkel_plotPolytopes(polytopes,[],'-',2,[0.5 0 0]);
%      fig2 = fcn_VSkel_plotPolytopes(polytopes,998,'-',2,[0 0 0.5],[-1 4 -1 2]);
%      fig3 = fcn_VSkel_plotPolytopes(polytopes,999,'-',2,[0 0.5 0],[-1 4 -1 2],'equal');
%      fig4 = fcn_VSkel_plotPolytopes(polytopes,1000,'-',2,[0 0 0],[-1 4 -1 2],'equal',[1 0 0 0 0.5]);
%      % Plot the same squares again, shifted up, over the first figure
%      clear polytopes2
%      polytopes2(1).vertices = polytopes(1).vertices + [0 0.5];
%      polytopes2(2).vertices = polytopes(2).vertices + [0 0.5];
%      fcn_VSkel_plotPolytopes(polytopes2,fig1,'r-',2)
%      % The same plot as fig2, in the Name=Value form
%      fig5 = fcn_VSkel_plotPolytopes(polytopes, LineSpec='-', LineWidth=2, ...
%          Color=[0 0 0.5], AxisLimits=[-1 4 -1 2], FigNum=1001);
%
% For more examples, see: script_test_fcn_VSkel_plotPolytopes.m
%
% This function was written on 2018_12_10 by Seth Tau
% Questions or comments? sat5340@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)


% REVISION HISTORY:
% 2021_06_06 - S.Brennan
% -- revised from fcn_plot_polytopes
% -- added revisions to prep for MapGen library
% 2021_06_07 - S.Brennan
% -- updated examples in header
% -- added test script for function
% 2023_01_15 - S.Brennan
% -- uses narginchk now
% 2023_02_20 - S.Brennan
% -- checks if figure exists
% 2025_04_25 by Sean Brennan
% -- added global debugging options
% -- switched input checking to fcn_DebugTools_checkInputsToFunctions
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- the EXAMPLES section no longer names fcn_VSkel_haltonVoronoiTiling,
%    which is not in this repo (VertexSkeleton W003, CL9)
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - takes Name=Value options (LineSpec, LineWidth, Color, AxisLimits,
%   % AxisStyle, FillInfo, FigNum last), as in the IVSG template; the older
%   % positional form still works (VertexSkeleton W006, D020). The header
%   % says how the two forms are told apart.
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - fast mode (FigNum=-1) skips the input checks and plots into the current
%   % figure; it called figure(-1) and stopped with an error
%   % (VertexSkeleton W013)
% - gives back the figure handle also when given an axes handle, and no
%   % longer brings that figure forward (W013)
% - every plotting call names its axes; the axis limits and style are set
%   % only when given
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - IVSG function template v1.1 line; every plotting call already took the
%   % axes handle (2026_12_13), so nothing else changed. Fast mode still
%   % plots into the current figure, as its header says (VertexSkeleton
%   % W030, Q090 A)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TO-DO lists the lines no test runs (coverage, VertexSkeleton W014); no code changed
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the commented-out input checks name fcn_VSkel_checkInput, not DebugTools;
%   % the library needs no other repo (VertexSkeleton W041, D053)

% TO DO
% - Not run by any test (coverage 2026-12-15, W014): lines 249-251, 396 (debug printing); left as they are

%% Split the inputs into the old positional form and the Name=Value options
% The old form's trailing inputs are found by type, so an arguments block
% cannot hold them; see "How the two forms are told apart" in the header.
optionNames = {'LineSpec','LineWidth','Color','AxisLimits','AxisStyle','FillInfo','FigNum'};
[positionalInputs, nameValueOptions] = fcn_INTERNAL_splitInputs(varargin, optionNames);

% The old positional form: FIG_NUM, LINE_SPEC, LINE_WIDTH, then optional
% inputs found by their type. Inputs not given are left empty.
Npositional = length(positionalInputs);
fig_num = [];
line_spec = [];
line_width = [];
if Npositional>=1
    fig_num = positionalInputs{1};
end
if Npositional>=2
    line_spec = positionalInputs{2};
end
if Npositional>=3
    line_width = positionalInputs{3};
end

% The optional inputs of the old form, found by their type
color = []; axis_limits = []; axis_style = []; fill_info = []; % initialize empty values
for arg = 4:Npositional
    argument = positionalInputs{arg};
    arg_size = length(argument);
    if ischar(argument)
        axis_style = argument; % axis style (ie square or equal)
    elseif arg_size == 0
        % Do nothing - user left it blank
    elseif arg_size == 3
        color = argument; % color to plot polytopes
    elseif arg_size == 4
        axis_limits = argument; % limits of x and y axes
    elseif arg_size == 5
        fill_info = argument; % all the fill information [Y/N R G B alpha]
    else
        warning('Invalid argument. Argument ignored.')
    end
end

% Merge the two forms: an input given both ways is an error; otherwise use
% the one given (an empty input counts as not given)
fig_num     = fcn_INTERNAL_mergeForms(fig_num,     nameValueOptions.FigNum,     'FIG_NUM',     'FigNum');
line_spec   = fcn_INTERNAL_mergeForms(line_spec,   nameValueOptions.LineSpec,   'LINE_SPEC',   'LineSpec');
line_width  = fcn_INTERNAL_mergeForms(line_width,  nameValueOptions.LineWidth,  'LINE_WIDTH',  'LineWidth');
color       = fcn_INTERNAL_mergeForms(color,       nameValueOptions.Color,      'COLOR',       'Color');
axis_limits = fcn_INTERNAL_mergeForms(axis_limits, nameValueOptions.AxisLimits, 'AXIS_LIMITS', 'AxisLimits');
axis_style  = fcn_INTERNAL_mergeForms(axis_style,  nameValueOptions.AxisStyle,  'AXIS_STYLE',  'AxisStyle');
fill_info   = fcn_INTERNAL_mergeForms(fill_info,   nameValueOptions.FillInfo,   'FILL_INFO',   'FillInfo');

% The defaults, for the Name=Value form (the old form always gives
% LINE_SPEC and LINE_WIDTH)
if isempty(line_spec)
    line_spec = '-';
end
if isempty(line_width)
    line_width = 1;
end
if isempty(fill_info)
    fill_info = [0 0 0 0 0]; % no fill
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the FigNum option is given
% a value of -1, which is not a valid figure number.
flag_max_speed = 0;
if isequal(fig_num,-1)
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
    if 1 == flag_check_inputs

        % Are there the right number of inputs? The old positional form
        % has FIG_NUM, LINE_SPEC and LINE_WIDTH, then up to 4 more
        % (polytopes plus 3 to 7 inputs, as narginchk(4,8) checked before
        % the Name=Value form was added). The Name=Value form may have none.
        if isempty(nameValueOptions.Given) && (Npositional<3 || Npositional>7)
            error('fcn_VSkel_plotPolytopes needs POLYTOPES, FIG_NUM, LINE_SPEC and LINE_WIDTH, then up to 4 more inputs; or POLYTOPES then Name=Value options.');
        end
        if ~isempty(nameValueOptions.Given) && Npositional>7
            error('fcn_VSkel_plotPolytopes was given too many positional inputs.');
        end

        % % Check the polytopes input, make sure it is 'polytopes' type
        % fcn_VSkel_checkInput(...
        %     polytopes, 'polytopes');
        % 
        % 
        % % Check the exp_dist input, make sure it is 'positive_column_of_numbers' type
        % fcn_VSkel_checkInput(...
        %     exp_dist, 'positive_1column_of_numbers',1);

    end
end



%% open figures
% Find the figure and the axes to plot into. Every case gives back the
% figure, also when an axes handle is given (before 2026_12_13 that case
% gave back nothing; VertexSkeleton W013).
if 1==flag_max_speed
    % Fast mode (FigNum=-1): plot into the current figure, making one if
    % none is open. (Before 2026_12_13 this called figure(-1) and stopped
    % with an error; VertexSkeleton W013.)
    fig = gcf;
    axesHandle = fcn_INTERNAL_currentAxes(fig);
elseif isempty(fig_num)
    fig = figure; % create new figure with next default index
    axesHandle = fcn_INTERNAL_currentAxes(fig);
elseif isgraphics(fig_num,'axes')
    % The handle is an axes: plot into it, not into a new figure. Make it
    % the current axes of its figure without bringing the figure forward.
    axesHandle = fig_num;
    fig = ancestor(axesHandle,'figure');
    set(fig,'CurrentAxes',axesHandle);
else
    fig = figure(fig_num); % open specific figure
    axesHandle = fcn_INTERNAL_currentAxes(fig);
end
hold(axesHandle,'on'); % allow multiple plot calls

%% determine color and axis values
% (found above, from either form)
plots = 1; % basic plot
if ~isempty(color)
    plots = 2; % specific color plot
end


% if nargin == 4
%     plots = 1; % basic plot
% else % nargin > 4
%     if length(varargin{1}) == 3 % first optional argument is color
%         color = varargin{1}; % color to plot polytopes
%         plots = 2; % plot polytopes with special color
%         if nargin == 8 % color, limits, limit style, and fill info specified
%             axis_limits = varargin{2}; % limits of x and y axes
%             axis_style = varargin{3}; % axis style (ie square or equal)
%             fill_info = varargin{4}; % all the fill information [Y/N R G B alpha]
%         elseif nargin == 7 % color, limits, and limit style or fill info
%             axis_limits = varargin{2}; % limits of x and y axes
%             if ischar(varargin{3}) % limit style specified
%                 axis_style = varargin{3}; % axis style (ie square or equal)
%             else % fill info specified
%                 fill_info = varargin{3}; % all the fill information [Y/N R G B alpha]
%             end
%         elseif nargin == 6 % only color and limits specified
%             if length(varargin{2}
%             axis_limits = varargin{2}; % limits of x and y axes
%         end
%     elseif length(varargin{1}) == 4 % first optional argument is axis limits
%         plots = 1; % basic plot
%         axis_limits = varargin{1}; % limits of x and y axes
%         if nargin == 6 % only color and limits specified
%             axis_style = varargin{2}; % axis style (ie square or equal)
%         end
%     else % first optional argument is fill info
%
%     end
% end

%% plot polytopes
% Plot polytope as filled object, using 'fill'
if fill_info(1) == 1
    for polys = 1:size(polytopes,2)
        filler = fill(axesHandle,polytopes(polys).vertices(:,1)',polytopes(polys).vertices(:,2)',fill_info(2:4));
        filler.FaceAlpha = polytopes(polys).cost;
    end
end

% Fill in the x and y data
polytope_plot_data_x = [];
polytope_plot_data_y = [];
for polys = 1:size(polytopes,2) % plot each polytope
    polytope_plot_data_x = [polytope_plot_data_x; polytopes(polys).vertices(:,1); nan]; %#ok<AGROW>
    polytope_plot_data_y = [polytope_plot_data_y; polytopes(polys).vertices(:,2); nan]; %#ok<AGROW>
end

% Plot polytope edges depending on line style
if plots == 1 % basic plot
    plot(axesHandle,polytope_plot_data_x,polytope_plot_data_y,line_spec,'linewidth',line_width)
else
    plot(axesHandle,polytope_plot_data_x,polytope_plot_data_y,line_spec,'Color',color,'linewidth',line_width)
end

% Axis limits and style, only if given (otherwise MATLAB chooses)
if ~isempty(axis_limits)
    axis(axesHandle,axis_limits);
end
if ~isempty(axis_style)
    axis(axesHandle,axis_style);
end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function

% The commented-out code below is kept from earlier work; it is not used.


%{

function [map_polytopes,all_pts,mu_rad_final,sigma_rad_final] = ...
    fcn_VSkel_polytopeVSkel(...
    low_pt,high_pt,...
    xlow,xhigh,ylow,yhigh,...
    des_radius,sigma_radius,min_rad,shrink_seed)
% fcn_VSkel_polytopeVSkel creates a polytope map generated by a Halton
% set polytopes, with given desired radius and standard deviation in
% radius.
%
% FORMAT:
%
% [map_polytopes,all_pts,mu_rad_final,sigma_rad_final] = ...
%     fcn_VSkel_polytopeVSkel(...
%     low_pt,high_pt,...
%     xlow,xhigh,ylow,yhigh,...
%     des_radius,sigma_radius,min_rad,shrink_seed)
%
% INPUTS:
%
%    Halton_range: 1 x 2 vector of [low high] range of Halton points to use
%    to generate the tiling
%
%    xlow:
%
%    xhigh:
%
%    ylow:
%
%    yhigh:
%
%    des_radius:
%
%    sigma_radius:
%
%    min_rad:
%
%    shrink_seed:
%
%    (OPTIONAL INPUTS)
%
%     fig_num: a figure number to plot results.
%
% OUTPUTS:
%
%     map_polytopes: an N x 2 matrix representing the [x y] vector of starting
%     points of the "walls", where N is # of wall segments
%
%     all_pts: an N x 2 matrix representing the [x y] vector of ending
%     points of the "walls", where N is # of wall segments
%
%     mu_rad_final:
%
%     sigma_rad_final
%
% EXAMPLES:
%
% See the script: script_test_fcn_VSkel_polytopeVSkel
% for a full test suite.
%
% This function was written on 2020_06_06 by S. Brennan by editing
% fcn_basic_polytope_map_generation written by S. Tau.
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
% 2021_06_06
% -- first written by S. Brennan.

%% Debugging and Input checks
flag_check_inputs = 1; % Set equal to 1 to check the input arguments
flag_do_plot = 0;      % Set equal to 1 for plotting
flag_do_debug = 0;     % Set equal to 1 for debugging

if flag_do_debug
    fig_for_debug = 9993;
    st = dbstack; %#ok<*UNRCH>
    fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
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

if flag_check_inputs
%     % Are there the right number of inputs?
%     if nargin < 0 || nargin > 1
%         error('Incorrect number of input arguments')
%     end

    %     % Check the wall_start input
    %     fcn_vis_checkInputsToFunctions(...
    %         wall_start, '2column_of_numbers');
    %
    %     % Use wall_start to calculate the number of walls
    %     Nwalls = length(wall_start(:,1));
    %
    %     % Check the wall_end input
    %     fcn_vis_checkInputsToFunctions(...
    %         wall_end, '2column_of_numbers',Nwalls);
    %
    %     % Check the sensor_location input
    %     fcn_vis_checkInputsToFunctions(...
    %         sensor_location, '2column_of_numbers',[1 1]);
end

%
% % Does user want to show the plots?
% if 1 == nargin
%     fig_num = varargin{end};
%     figure(fig_num);
%     flag_do_plot = 1;
% else
%     if flag_do_debug
%         fig = figure;
%         fig_for_debug = fig.Number;
%         flag_do_plot = 1;
%     end
% end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%Halton_range = [low_pt, high_pt];

% generate Voronoi tiling from Halton points
tiled_polytopes = fcn_VSkel_haltonVoronoiTiling(low_pt,high_pt);
% remove the edge polytope that extend past the high and low points
trim_polytopes = fcn_polytope_editing_remove_edge_polytopes(tiled_polytopes,xlow,xhigh,ylow,yhigh);
% shink the polytopes so that they are no longer tiled
rng(shrink_seed) % set the random number generator with the shrink seed
[map_polytopes,mu_rad_final,sigma_rad_final] = fcn_VSkel_polytopeShrinkToRadius(trim_polytopes,des_radius,sigma_radius,min_rad);

% gather data on all the points
point_tot = length([map_polytopes.xv]); % total number of vertices in the polytopes
beg_end = zeros(1,point_tot); % is the point the start/end of an obstacle
curpt = 0;
for poly = 1:size(map_polytopes,2) % check each polytope
    verts = length(map_polytopes(poly).xv);
    map_polytopes(poly).obs_id = ones(1,verts)*poly; % obs_id is the same for every vertex on a single polytope
    beg_end([curpt+1,curpt+verts]) = 1; % the first and last vertices are marked with 1 and all others are 0
    curpt = curpt+verts;
end
obs_id = [map_polytopes.obs_id];
all_pts = [[map_polytopes.xv];[map_polytopes.yv];1:point_tot;obs_id;beg_end]'; % all points [x y point_id obs_id beg_end]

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

% if flag_do_plot
%     fcn_Vis_plotWalls(...
%         wall_start,wall_end,...
%         fig_num);
% end
%
% if flag_do_debug
%     fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
% end


end % Ends the function
%}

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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% fcn_INTERNAL_splitInputs
function [positionalInputs, nameValueOptions] = fcn_INTERNAL_splitInputs(inputs, optionNames)
% Splits the inputs after POLYTOPES into the old positional form and the
% Name=Value options. The options start at the first input that is text
% equal to an option name (any letter case) from which the inputs come in
% name/value pairs, all with option names. Everything before it is the old
% positional form. nameValueOptions has one field per option name (empty
% if not given), and the field Given lists the options given.
Ninputs = length(inputs);
firstOptionIndex = Ninputs + 1;
for ith_input = 1:Ninputs
    if fcn_INTERNAL_isOptionName(inputs{ith_input}, optionNames) && 0==mod(Ninputs-ith_input+1, 2)
        namesFromHere = inputs(ith_input:2:Ninputs);
        if all(cellfun(@(oneName) fcn_INTERNAL_isOptionName(oneName, optionNames), namesFromHere))
            firstOptionIndex = ith_input;
            break
        end
    end
end
positionalInputs = inputs(1:firstOptionIndex-1);

% Fill in the options given, under their exact names
for ith_name = 1:length(optionNames)
    nameValueOptions.(optionNames{ith_name}) = [];
end
nameValueOptions.Given = {};
for ith_pair = firstOptionIndex:2:Ninputs
    thisName = optionNames{strcmpi(char(inputs{ith_pair}), optionNames)};
    if any(strcmp(thisName, nameValueOptions.Given))
        error('The option %s was given more than once.', thisName);
    end
    nameValueOptions.(thisName) = inputs{ith_pair+1};
    nameValueOptions.Given{end+1} = thisName;
end
end % Ends fcn_INTERNAL_splitInputs

%% fcn_INTERNAL_isOptionName
function flag_isOptionName = fcn_INTERNAL_isOptionName(oneInput, optionNames)
% True if the input is text (a character row or a single string) equal to
% one of the option names, in any letter case
flag_isOptionName = false;
if (ischar(oneInput) && (isrow(oneInput) || isempty(oneInput))) || (isstring(oneInput) && isscalar(oneInput))
    flag_isOptionName = any(strcmpi(char(oneInput), optionNames));
end
end % Ends fcn_INTERNAL_isOptionName

%% fcn_INTERNAL_currentAxes
function axesHandle = fcn_INTERNAL_currentAxes(figHandle)
% The figure's current axes, so that a second call plots over the first;
% if the figure has no axes yet, new axes are made in it
axesHandle = get(figHandle,'CurrentAxes');
if isempty(axesHandle)
    axesHandle = axes(figHandle);
end
end % Ends fcn_INTERNAL_currentAxes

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

