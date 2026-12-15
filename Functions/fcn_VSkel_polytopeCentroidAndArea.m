function [ ...
Centroid, ...
Area ...
] = ...
fcn_VSkel_polytopeCentroidAndArea( ...
vertices, ...
figNumPositional, ...
options ...
)
% fcn_VSkel_polytopeCentroidAndArea
% calculates the centroid and area of a closed polytope.
%
%
%
% FORMAT:
%
%    [ ...
%    Centroid, ...
%    Area ...
%    ] = ...
%    fcn_VSkel_polytopeCentroidAndArea( ...
%    vertices, ...
%    (FigNum=figNum) ...
%    )
%
%    The older positional form (vertices, fig_num) still works, for
%    existing callers; it will be removed once no caller uses it. Giving
%    the figure number both ways at once is an error.
%    Old name -> new name: fig_num (positional; figNumPositional inside the code) -> FigNum
%
% INPUTS:
%
%     vertices: the list of verticies used to perform calculation, in
%     format [x y] where x and y are column vectors. X: x coordinates of
%     the polytope (with the same first and last point)  Y: y coordinates
%     of the polytope (with the same first and last point)
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     FigNum: any number that acts as a figure number output, causing a
%     figure to be drawn showing results. If empty (the default), no
%     figure is drawn. If set to -1, skips any input checking or
%     debugging, no figures will be generated, and sets up code to
%     maximize speed.
%
% 
% OUTPUTS:
% 
%     Centroid: the calculated centroid of the polytope, given as 
%     [x-coordinate y_coordinate]
% 
%     Area: the unsigned area enclosed by the polytope
% 
% 
% DEPENDENCIES:
% 
%     fcn_DebugTools_checkInputsToFunctions
% 
% 
% EXAMPLES:
% 
% See the script: script_test_fcn_VSkel_polytopeCentroidAndArea
% for a full test suite.
% 
% This function was written on 2021_07_02 by Sean Brennan
% Questions or comments? contact sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

%
% REVISION HISTORY:
% 
% 2021_02_23 by Seth Tau
% -- Added comments
% 2021_03_02 by Seth Tau
% -- Removed old add path stuff on 
% 2021_07_02
% -- Cleaned up arguments a bit to compactify x,y coordinate convention
% -- rebased code to MapGen format
% 2022_02_17 - S. Brennan
% -- Fixed bug when someone passes a line segment or repeated point
% sequence, causing Area to be zero. Get a divide-by-zero problem. This is
% fixed now via an if-statement check which uses the mean of points if A=0.
% 2025_04_25 by Sean Brennan
% -- added global debugging options
% -- switched input checking to fcn_DebugTools_checkInputsToFunctions
% 2025_04_29 by Sean Brennan
% -- copied test script out of MapGen and into VSkel
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - takes Name=Value options (FigNum last), as in the IVSG template; the
%   % older positional form still works (VertexSkeleton W006, D020)
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the centroid is right for clockwise shapes too: the formula divides by
%   % the signed area, whose sign cancels; only a shape with no area uses
%   % the mean of its corners. The plot uses the Centroid output, so a
%   % figure number no longer errors on unset Cx, Cy (VertexSkeleton B020)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - IVSG function template v1.1 line; the plot already gave its axes
%   % handle to every plotting call, so nothing else changed
%   % (VertexSkeleton W030, Q090 A)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TO-DO lists the lines no test runs (coverage, VertexSkeleton W014); no code changed
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the old positional figure-number input is now called figNumPositional
%   % (it was fig_num), without the underscore the template asks to avoid;
%   % callers are unchanged (VertexSkeleton W036, Q108)

% TO DO
% - Not run by any test (coverage 2026-12-15, W014): lines 157-159, 197-199, 272 (debug printing and debug figure); left as they are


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
    if 1 == flag_check_inputs

        % The number of inputs and the option names are checked by the
        % arguments block above

        % Check the vertices input, make sure it is '2column_of_numbers' type
        fcn_DebugTools_checkInputsToFunctions(...
            vertices, '2column_of_numbers');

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

%% Start of main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%See: http://patorjk.com/software/taag/#p=display&f=Big&t=Main
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§

% current points
xi = vertices(1:end-1,1); 
yi = vertices(1:end-1,2);

% next points
xip1 = vertices(2:end,1); 
yip1 = vertices(2:end,2);

% signed area: positive when the corners go counter-clockwise, negative
% when they go clockwise
A = sum(xi.*yip1 - xip1.*yi)/2;

% Centroid calculation. The sums below change sign with the direction of
% the corners, just as A does, so dividing by the signed A gives the same
% centroid for either direction (VertexSkeleton B020: before 2026_12_13 a
% clockwise shape got the mean of its corners instead). Only a shape with
% no area at all (a point, or a line traced back and forth) uses the mean
% of its corners, to avoid dividing by zero.
if A~=0
    Cx = sum((xi+xip1).*(xi.*yip1 - xip1.*yi))/(6*A); % centroid x coordinate
    Cy = sum((yi+yip1).*(xi.*yip1 - xip1.*yi))/(6*A); % centroid y coordinate
    Centroid = [Cx, Cy];
else
    Centroid = [mean(xi) mean(yi)];
end

Area = abs(A); % unsigned area


%§
%% Plot the results (for debugging)?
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
    figHandle = figure(figNum);
    clf(figHandle);
    axesHandle = axes(figHandle);
    hold(axesHandle,'on');

    plot(axesHandle,vertices(:,1),vertices(:,2),'b-','linewidth',2);

    % The centroid, from the output (Cx and Cy are not set for a shape
    % with no area; VertexSkeleton B020)
    plot(axesHandle,Centroid(1),Centroid(2),'go','Markersize',10);

end % Ends the flag_do_plot if statement

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end


end % Ends the function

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

    
