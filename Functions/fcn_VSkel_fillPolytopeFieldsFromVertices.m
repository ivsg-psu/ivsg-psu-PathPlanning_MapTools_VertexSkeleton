function [ ...
    filled_polytopes ...
    ] = ...
    fcn_VSkel_fillPolytopeFieldsFromVertices( ...
    polytopes, ...
    is_nonconvex, ...
    figNumPositional, ...
    options ...
    )
% fcn_VSkel_fillPolytopeFieldsFromVertices
% Given a polytoope structure array where the vertices field is filled,
% calculates the values for all the other fields.
%
%
%
% FORMAT:
%
%    [ ...
%    filled_polytopes ...
%    ] = ...
%    fcn_VSkel_fillPolytopeFieldsFromVertices( ...
%    polytopes, ...
%    (IsNonconvex=isNonconvex), ...
%    (FigNum=figNum) ...
%    )
%
%    The older positional form (polytopes, is_nonconvex, fig_num) still
%    works, for existing callers; it will be removed once no caller uses
%    it. Giving an input both ways at once is an error.
%    Old name -> new name: is_nonconvex -> IsNonconvex,
%    fig_num (positional; figNumPositional inside the code) -> FigNum
%
% INPUTS:
%
%     polytopes: an individual structure or structure array of 'polytopes'
%     type that stores the polytopes to be filled
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     IsNonconvex: 1 (true) if the polytopes may be non-convex, 0 (false,
%     the default) if they must all be convex. With 0, a non-convex
%     polytope is an error.
%
%      FigNum: a figure number to plot results. If empty (the default), no
%      figure is drawn. If set to -1, skips any
%      input checking or debugging, no figures will be generated, and sets
%      up code to maximize speed. As well, if given, this forces the
%      variable types to be displayed as output and as well makes the input
%      check process verbose.

% OUTPUTS:
%
%     filled_polytopes: the polytopes array with all fields completed
%
%
% DEPENDENCIES:
%
%     fcn_VSkel_polytopeCentroidAndArea
%     fcn_VSkel_checkInput
%
%
% EXAMPLES:
%
% See the script: script_test_fcn_VSkel_fillPolytopeFieldsFromVertices
% for a full test suite.
%
% This function was written on 2021_07_02 by Sean Brennan
% Questions or comments? contact sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

%
% REVISION HISTORY:
%
% 2021_07_02 by Sean Brennan
% -- first write of function
% 2023_03_13 by Sean Brennan
% -- added check and fix for ensuring verticies are counter-clockwise
% 2025_04_25 by Sean Brennan
% -- added global debugging options
% -- switched input checking to fcn_DebugTools_checkInputsToFunctions
% -- fixed argument list to make figure number last to be consistent with
% other functions, and changed all functions/scripts that call this
% function to correct this
% 2025_04_29 by Sean Brennan
% -- copied test script out of MapGen and into VSkel
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- a non-convex polytope's vertices and angles are printed only when that
%    % is an error or when debugging, no longer on every call (W009)
% -- for a clockwise input, xv, yv, distances, mean and area now come from
%    % the vertices after they are turned counter-clockwise (B019)
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - takes Name=Value options (IsNonconvex, FigNum last), as in the IVSG
%   % template; the older positional form still works (VertexSkeleton
%   % W006, D020)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - IVSG function template v1.1: the plot gives its axes handle to every
%   % plotting call (VertexSkeleton W030, Q090 A)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TO-DO lists the lines no test runs (coverage, VertexSkeleton W014); no code changed
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - a repeated corner no longer ends in an error: the degenerate polytope
%   % is returned with NaN vertices, mean, area and radii (VertexSkeleton
%   % B028, Q096 A)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the old positional figure-number input is now called figNumPositional
%   % (it was fig_num), without the underscore the template asks to avoid;
%   % callers are unchanged (VertexSkeleton W036, Q108)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - inputs checked by fcn_VSkel_checkInput (in the arguments block where the
%   % input is required), not DebugTools; the library needs no other repo
%   % (VertexSkeleton W041, D053)

% TO DO
% - Not run by any test (coverage 2026-12-15, W014): lines 175-177, 221-223, 356 (debug printing and debug figure); left as they are


% Declare the inputs. This block only names the inputs and sets the
% defaults: it has no class, size, or validator checks, so it adds little
% time to each call. The real input checks are in the gated section
% below, which can be skipped with FigNum=-1.
arguments
    polytopes
    is_nonconvex = []        % old positional form, kept for existing callers
    figNumPositional = []    % old positional form, kept for existing callers
    options.IsNonconvex = [] % new Name=Value form; 1 if the polytopes may be non-convex
    options.FigNum = []      % new Name=Value form; figure to plot in, -1 for fast mode
end

% Merge the two forms of each optional input: giving one both ways is an
% error; otherwise use the one given, then the default. (An empty value
% counts as not given.)
isNonconvex = options.IsNonconvex;
if ~isempty(is_nonconvex)
    if ~isempty(isNonconvex)
        error('IsNonconvex was given twice: as the old positional input and as IsNonconvex. Give only IsNonconvex.');
    end
    isNonconvex = is_nonconvex;
end
if isempty(isNonconvex)
    isNonconvex = 0; % The default: all polytopes must be convex
end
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
    if 1 == flag_check_inputs

        % The number of inputs and the option names are checked by the
        % arguments block above

        % Check the polytopes input, make sure it has vertices
        if ~isfield(polytopes,'vertices')
            error('Field of vertices was not found');
        end

        % Check the vertices input to have 4 or more rows, 2 columns
        %     fcn_VSkel_checkInput(...
        %         polytopes.vertices, '2column_of_numbers',[4 5]);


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

% Initialize variables
filled_polytopes = polytopes;
num_poly = length(polytopes);

% Loop over each polytope, filling in data for each
for ith_poly = 1:num_poly

    % check that verticies are counter-clockwise by calculating the angles.
    [angles, ~, ~] = fcn_VSkel_polytopeFindVertexAngles(...
        filled_polytopes(ith_poly).vertices);

    % Confirm that all angles are positive
    if ~all(angles>=0)
        if any(isnan(angles)) % This happens when there is a repeating point, which is a degenerate poly
            filled_polytopes(ith_poly).vertices = nan(length(filled_polytopes(ith_poly).vertices),2);
        elseif all(angles<=0)
            filled_polytopes(ith_poly).vertices = flipud(filled_polytopes(ith_poly).vertices);
        else
            % The angles have mixed signs: the polytope is not convex. Print
            % its vertices and angles only when that is an error (below) or
            % when debugging, not on every call (VertexSkeleton W009)
            if flag_do_debug || ~isNonconvex
                fprintf(1,'Verticies:\n');
                for ith_vertex = 1:length(filled_polytopes(ith_poly).vertices)
                    fprintf(1,'%.2f %.2f\n',filled_polytopes(ith_poly).vertices(ith_vertex,1),filled_polytopes(ith_poly).vertices(ith_vertex,2))
                end
                fprintf(1,'\nAngles:\n');
                for ith_angle = 1:length(angles)
                    fprintf(1,'%.2f\n',angles(ith_angle));
                end
            end
            if ~isNonconvex
                error('All vertices must be organized counter-clockwise, e.g. with positive cross-products. This error will get thrown for nonconvex obstacles.  Did you mean intentionally create nonconvex obstalces? If so you must pass IsNonconvex=1 to fcn_VSkel_fillPolytopeFieldsFromVertices to turn off this error.');
            end
        end
    end

    % adjust polytopes. These use the vertices as fixed above (turned
    % counter-clockwise if they were clockwise), not the input's
    % (VertexSkeleton B019)
    theseVertices = filled_polytopes(ith_poly).vertices;
    filled_polytopes(ith_poly).xv        = (theseVertices(1:end-1,1)');
    filled_polytopes(ith_poly).yv        = (theseVertices(1:end-1,2)');
    filled_polytopes(ith_poly).distances = ...
        sum((theseVertices(1:end-1,:) - ...
        theseVertices(2:end,:)).^2,2).^0.5;

    % Calculate the mean and area. A degenerate polytope (its vertices set
    % to NaN above) has neither, and the centroid function refuses NaN
    % vertices, so its mean and area are NaN (VertexSkeleton B028)
    if all(isnan(theseVertices),'all')
        filled_polytopes(ith_poly).mean = [NaN NaN];
        filled_polytopes(ith_poly).area = NaN;
    else
        [filled_polytopes(ith_poly).mean,filled_polytopes(ith_poly).area] = ...
            fcn_VSkel_polytopeCentroidAndArea(theseVertices);
    end

    % Find max radius
    radii = sum(...
        (filled_polytopes(ith_poly).vertices(1:end-1,:) - ...
        ones(length(filled_polytopes(ith_poly).xv),1)*filled_polytopes(ith_poly).mean).^2,2).^0.5;
    filled_polytopes(ith_poly).max_radius = ...
        max(radii);
    filled_polytopes(ith_poly).min_radius = ...
        min(radii);
    filled_polytopes(ith_poly).mean_radius = ...
        mean(radii);
    filled_polytopes(ith_poly).radii = radii;
    filled_polytopes(ith_poly).cost = rand;
end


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
    % Prep the figure. Every plotting call below is given the figure or
    % axes handle, so nothing can land in another figure, even if MATLAB
    % makes another figure current part way through (it can, in hidden
    % runs). The figure's current axes are used, so the plot goes over
    % anything already drawn there, as before.
    figHandle = figure(figNum);
    axesHandle = get(figHandle,'CurrentAxes');
    if isempty(axesHandle)
        axesHandle = axes('Parent',figHandle);
    end
    hold(axesHandle,'on');

    % plot the polytopes
    fcn_VSkel_plotPolytopes(filled_polytopes,axesHandle,'b',2);

    % plot the means in black
    temp = zeros(length(filled_polytopes),2);
    for ith_poly = 1:length(filled_polytopes)
        temp(ith_poly,:) = filled_polytopes(ith_poly).mean;
    end
    plot(axesHandle,temp(:,1),temp(:,2),'ko','Markersize',3);
    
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



