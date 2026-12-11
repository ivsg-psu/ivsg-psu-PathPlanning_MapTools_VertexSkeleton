function [shrunk_polytopes, cut_distance, vertexSkeleton] = ...
    fcn_VSkel_polytopeShrinkFromEdges(...
    shrinker,...
    edge_cut,...
    varargin)
% fcn_VSkel_polytopeShrinkFromEdges cuts edges off a polytope
% Each edge is moved inward by the same distance, edge_cut, so the whole
% polytope is trimmed exactly the same amount from each edge. As a
% non-convex shape shrinks it can split into several pieces, so the output
% can hold several polytopes.
%
% This is implemented in three steps:
% 1. Calculate the vertex skeleton of the polytope
% (fcn_VSkel_polytopeFindVertexSkeleton), or use the skeleton if the user
% provides it as inputs. This is by far the slowest step, and it only
% needs to be done once per polytope.
%
% 2. Shrink: find the skeleton stage (depth) the cut falls in, and move
% each piece at that depth the rest of the way. This is done by
% fcn_VSkel_polytopeShrinkFromEdges_fast, which holds the calculation.
%
% 3. Convert the resulting vertices into the standard polytope form.
%
% FORMAT:
%
% [shrunk_polytopes, cut_distance, vertexSkeleton] = ...
%     fcn_VSkel_polytopeShrinkFromEdges(...
%     shrinker,...
%     edge_cut,...
%     (cut_distance, vertexSkeleton),...
%     (flag_keepCollapsed),...
%     (fig_num))
%
% The allowed calls are:
%     (shrinker, edge_cut)
%     (shrinker, edge_cut, fig_num)
%     (shrinker, edge_cut, cut_distance, vertexSkeleton)
%     (shrinker, edge_cut, cut_distance, vertexSkeleton, fig_num)
%     (shrinker, edge_cut, cut_distance, vertexSkeleton, flag_keepCollapsed, fig_num)
%
% INPUTS:
%
%     shrinker: the polytope to shrink, a structure whose vertices field
%     is filled: an (M+1)-by-2 matrix, counter-clockwise, first row
%     repeated at the end.
%
%     edge_cut: how far (m) every edge moves inward, measured
%     perpendicular to the edge.
%
%    (OPTIONAL INPUTS)
%
%     cut_distance, vertexSkeleton: the outputs of
%     fcn_VSkel_polytopeFindVertexSkeleton(shrinker.vertices, -1), or of
%     an earlier call to this function for the same polytope. Giving them
%     skips step 1, the slow step. Give both, or [] for both.
%
%     flag_keepCollapsed: 0 (default) leaves out pieces the cut has gone
%     past (they vanished) and pieces that are only a point or a line
%     segment, so every output is a true polygon; 1 keeps them as the
%     point or segment they collapsed to.
%
%     fig_num: a figure number to plot results. If set to -1, skips any
%     input checking or debugging, no figures will be generated, and sets
%     up code to maximize speed.
%
% OUTPUTS:
%
%     shrunk_polytopes: a 1-by-n structure array of shrunken polytopes,
%     one per piece left after the cut (n is 1 until the shape splits),
%     with the standard fields filled by
%     fcn_VSkel_fillPolytopeFieldsFromVertices:
%       vertices: a m+1-by-2 matrix of xy points with row1 = rowm+1, where m is
%         the number of the individual polytope vertices
%       xv: a 1-by-m vector of vertice x-coordinates
%       yv: a 1-by-m vector of vertice y-coordinates
%       distances: a 1-by-m vector of perimeter distances from one point to the
%         next point, distances(i) = distance from vertices(i) to vertices(i+1)
%       mean: centroid xy coordinate of the polytope
%       area: area of the polytope
%       max_radius: distance from the mean to the farthest vertex
%     Points and segments, kept only when flag_keepCollapsed is 1, come
%     after the polygons and have only the vertices field filled. When
%     nothing is left, a 0-by-0 structure array with the field vertices.
%
%     cut_distance, vertexSkeleton: the skeleton used (the outputs of
%     fcn_VSkel_polytopeFindVertexSkeleton), to pass back in on the next
%     call for the same polytope.
%
% DEPENDENCIES:
%
%     fcn_DebugTools_checkInputsToFunctions
%     fcn_VSkel_polytopeFindVertexSkeleton
%     fcn_VSkel_polytopeShrinkFromEdges_fast
%     fcn_VSkel_fillPolytopeFieldsFromVertices
%     fcn_VSkel_plotPolytopes
%
% % EXAMPLES:
%
%
% For additional examples, see: script_test_fcn_VSkel_polytopeShrinkFromEdges
%
% This function was written on 2021_08_02 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%

% Revision History:
% 2021_08_02 - S. Brennan
% -- first write of code within MapGen library
% 2022_02_13 - S.Brennan
% -- supress MATLAB's warning about flags
% 2023_01_15 - S.Brennan
% -- clean up comments
% 2025_04_25 by Sean Brennan
% -- added global debugging options
% -- switched input checking to fcn_DebugTools_checkInputsToFunctions
% 2025_04_29 by Sean Brennan
% -- Moved code into VSkel library
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- B008, D010, D011: moved to the non-convex vertex skeleton,
%    [cut_distance, vertexSkeleton] from fcn_VSkel_polytopeFindVertexSkeleton
%    (it had asked that function for three outputs, an error since its
%    2025 rewrite). Outputs are now [shrunk_polytopes, cut_distance,
%    vertexSkeleton]; several polytopes are returned when a shape splits.
%    The old skeleton inputs (new_vertices, new_projection_vectors,
%    cut_distance) are no longer accepted. New optional input
%    flag_keepCollapsed.
% -- The shrinking calculation now lives in one place,
%    fcn_VSkel_polytopeShrinkFromEdges_fast, which this function calls.

% TO DO
% -- none

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the fig_num variable input
% argument (varargin) is given a number of -1, which is not a valid figure
% number. The figure number is the last input when there are 3, 5 or 6
% inputs.
flag_max_speed = 0;
if any(nargin==[3 5 6]) && isequal(varargin{end},-1)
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
        % Are there the right number of inputs?
        narginchk(2,6);

        % Check the shrinker input
        fcn_DebugTools_checkInputsToFunctions(...
            shrinker, 'polytopes');

        % Check the edge_cut input
        fcn_DebugTools_checkInputsToFunctions(...
            edge_cut, 'positive_1column_of_numbers',1);

        % The skeleton inputs, if given, must be the new skeleton's
        % outputs (D011, Q017 A: the old cell-array form is not accepted)
        if nargin>=4 && ~(isempty(varargin{1}) && isempty(varargin{2}))
            if ~isnumeric(varargin{1}) || ~isstruct(varargin{2}) || ~isfield(varargin{2},'polytope')
                error(['fcn_VSkel_polytopeShrinkFromEdges: the skeleton inputs must be ' ...
                    '(cut_distance, vertexSkeleton) from fcn_VSkel_polytopeFindVertexSkeleton.']);
            end
        end
    end
end

% Does user want to input skeleton values?
cut_distance = [];
vertexSkeleton = [];
if nargin>=4
    cut_distance = varargin{1};
    vertexSkeleton = varargin{2};
end

% Does the user want to keep collapsed pieces (points and segments)?
flag_keepCollapsed = 0;
if nargin==6 && ~isempty(varargin{3})
    flag_keepCollapsed = varargin{3};
end

% Does user want to show the plots?
flag_do_plot = 0; % Default is no plotting
if  any(nargin==[3 5 6]) && (0==flag_max_speed) % Only create a figure if NOT maximizing speed
    temp = varargin{end}; % Last argument is always figure number
    if ~isempty(temp) % Make sure the user is not giving empty input
        fig_num = temp;
        flag_do_plot = 1; % Set flag to do plotting
    end
else
    if flag_do_debug % If in debug mode, do plotting but to an arbitrary figure number
        fig = figure;
        fig_num = fig.Number;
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

%% STEP 1. Calculate the vertex skeleton,
% or use the skeleton if the user provides it as inputs.
if isempty(cut_distance) || isempty(vertexSkeleton)
    if flag_do_plot
        % Plot the skeleton too, into the same figure
        [cut_distance, vertexSkeleton] = ...
            fcn_VSkel_polytopeFindVertexSkeleton(shrinker.vertices, fig_num);
    else
        [cut_distance, vertexSkeleton] = ...
            fcn_VSkel_polytopeFindVertexSkeleton(shrinker.vertices, -1);
    end
end

%% STEP 2. Shrink each piece to the cut (the calculation lives in _fast)
vertexOnlyPolytopes = fcn_VSkel_polytopeShrinkFromEdges_fast(...
    shrinker, edge_cut, cut_distance, vertexSkeleton, flag_keepCollapsed, -1);

%% STEP 3. Convert the resulting vertices into the standard polytope form
% Polygons (4 or more rows) get all their fields filled. Points (2 rows)
% and segments (3 rows) have no area, so only their vertices are kept;
% they are placed after the polygons.
Nrows = arrayfun(@(onePolytope) size(onePolytope.vertices,1), vertexOnlyPolytopes);
flag_isPolygon = Nrows > 3;

if any(flag_isPolygon)
    % A piece of a non-convex shape can itself be non-convex, so the
    % is_nonconvex flag (1) is passed; it only turns off the fill
    % function's error for non-convex vertices.
    shrunk_polytopes = fcn_VSkel_fillPolytopeFieldsFromVertices(vertexOnlyPolytopes(flag_isPolygon), 1);
else
    shrunk_polytopes = struct('vertices',{});
end
for ith_piece = find(~flag_isPolygon)
    shrunk_polytopes(end+1).vertices = vertexOnlyPolytopes(ith_piece).vertices; %#ok<AGROW>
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
    % Plot the input shrinker in red
    fcn_VSkel_plotPolytopes(shrinker,fig_num,'r',2);

    % Get this figure's axes by handle (never gca, which can point to
    % another figure in hidden runs)
    h_fig = figure(fig_num);
    ah = get(h_fig,'CurrentAxes');
    if isempty(ah)
        ah = axes('Parent',h_fig);
    end
    hold(ah,'on');
    grid(ah,'on');
    grid(ah,'minor');
    axis(ah,'equal');

    % Plot each output piece in blue: polygons as lines, points and
    % segments with markers so they can be seen
    for ith_piece = 1:length(shrunk_polytopes)
        these_vertices = shrunk_polytopes(ith_piece).vertices;
        if size(these_vertices,1) > 3
            plot(ah, these_vertices(:,1), these_vertices(:,2), 'b-', 'LineWidth', 2);
        else
            plot(ah, these_vertices(:,1), these_vertices(:,2), 'b.-', 'LineWidth', 2, 'MarkerSize', 20);
        end
    end

end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends function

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

% (none)

