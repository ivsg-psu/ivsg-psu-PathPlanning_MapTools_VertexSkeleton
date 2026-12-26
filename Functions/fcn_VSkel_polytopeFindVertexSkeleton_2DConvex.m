function [new_vertices, new_projection_vectors, cut_distance, flatCut] = ...
    fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(vertices, figNumPositional, options)
% Calculates the VertexSkeleton for a polytope, i.e. where the vertices
% would land if the polytope were shrunk.
%
% FORMAT:
%
% [new_vertices, new_projection_vectors, cut_distance, flatCut] = ...
% fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(vertices, (FigNum=figNum))
%
% The older positional form (vertices, fig_num) still works, for existing
% callers; it will be removed once no caller uses it.
%
% Old input name -> new option name: fig_num (positional; figNumPositional inside the code) -> FigNum
%
% INPUTS:
%
%     vertices: a m+1-by-2 matrix of xy points with row1 = rowm+1, where m is
%         the number of the individual polytope vertices
%
%    (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot results. If set to -1, skips
%      debugging, no figures will be generated, and sets up code to
%      maximize speed. The input checks always run: they are declared in
%      the arguments block and cost about a microsecond. Default is []
%      (no plot).
%
% OUTPUTS:
%
%     new_vertices: a cell array of dimension M, where each index 1:M
%     stores a N x 2 array of the coordinates of the nested shape inside,
%     with M = 1 being the starting shape (and with dimension K+1, where K
%     is number of vertices given), and N being smaller and smaller for
%     each M value.
%
%     new_projection_vectors: a cell array of M, where each index 1:M
%     stores a N x 2 array of the unit vectors that point
%     away from the vertices of the nested shape inside, with M = 1 being
%     the starting unit vectors and N being smaller and smaller for each M value.
%
%     cut_distance: an array of 1 x M, starting from 0 for M(1) to the
%     maximum cut distance that can be used, at M(end)
%
%     flatCut: the cut at which the shape has no area left. It is smaller
%     than the last cut distance when the shape ends as a line segment, which
%     goes on shrinking to its middle: a 2 x 1 rectangle is flat at 0.5, and
%     its last cut is 1 (VertexSkeleton Q178 A).
%
% DEPENDENCIES:
%
%     fcn_VSkel_checkInput
%     INTERNAL_fcn_findUnitDirectionVectors
%     fcn_VSkel_polytopeFindVertexAngles
%
% % EXAMPLES:
% For additional examples, see: script_test_fcn_VSkel_polytopeFindVertexSkeleton_2DConvex
%
% This function was written on 2022_02_15 by S. Brennan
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
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- renamed the file from fcn_VSkel_polytopeFindVertexSkeleton_2Dconvex.m
%    % to match the function name inside it, ..._2DConvex, and its test
%    % script (VertexSkeleton D007). No change to the code
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - takes Name=Value options (FigNum last), as in the IVSG template; the
%   % older positional form still works (VertexSkeleton W006, D020)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - IVSG function template v1.1: the debugging plots and the internal
%   % function's plot keep their figure and axes handles and give them to
%   % every plotting call; the main plot is drawn by
%   % fcn_VSkel_plotVertexSkeleton_2DConvex (VertexSkeleton W030, Q090 A)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TO-DO lists the lines no test runs (coverage, VertexSkeleton W014); no code changed
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the check of the final cut predicts it from the largest inscribed
%   % circle (new fcn_INTERNAL_predictFinalCut), not the first shape's
%   % largest edge cut, so a shape that ends in a line segment no longer
%   % warns wrongly; the warning's two numbers are in the right order
%   % (VertexSkeleton B029, Q097 A)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the old positional figure-number input is now called figNumPositional
%   % (it was fig_num), without the underscore the template asks to avoid;
%   % callers are unchanged (VertexSkeleton W036, Q108)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - inputs checked by fcn_VSkel_checkInput (in the arguments block where the
%   % input is required), not DebugTools; the library needs no other repo
%   % (VertexSkeleton W041, D053)
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new fourth output flatCut, the cut at which no area is left
%   % (VertexSkeleton Q178 A)


% TO DO
% - Not run by any test (coverage 2026-12-15, W014): lines 139-141, 168-171, 211-215, 281-291, 304, 366, 414, 456-458, 493-494 (debug printing and plots), 489-490, 552-592 (the internal function's plot, used only when debugging), 477 (cannot be reached: the internal call always gives 1 or 2 inputs); left as they are. These line numbers were re-found by their code after the input-check change; the next coverage run recounts them


% Declare the inputs. The vertices are checked here, every call (about a
% microsecond): N x 2 real numbers with no NaN. The figure number is only
% named, with its default.
arguments
    vertices {fcn_VSkel_checkInput(vertices,'2column_of_numbers')}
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
    flag_max_speed = 1;
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; % % % % Flag to plot the results for debugging
    MATLABFLAG_VSKEL_FLAG_DO_DEBUG = getenv("MATLABFLAG_VSKEL_FLAG_DO_DEBUG");
    if ~isempty(MATLABFLAG_VSKEL_FLAG_DO_DEBUG)
        flag_do_debug = str2double(MATLABFLAG_VSKEL_FLAG_DO_DEBUG);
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
% The inputs are checked by the arguments block above (the number of
% inputs, the option names, and the vertices, by fcn_VSkel_checkInput)


% Does user want to show the plots?
flag_do_plot = 0; % Default is no plotting
if ~isempty(figNum) && (0==flag_max_speed) % Only create a figure if NOT maximizing speed
    flag_do_plot = 1; % Set flag to do plotting
elseif flag_do_debug % If in debug mode, do plotting but to an arbitrary figure number
    fig = figure;
    fig_for_debug = fig.Number;
    figNum = fig_for_debug;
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

% Initialize results
iteration = 1; % Initialize iterations to 1
flag_stop_loop = 0;  % Set stop flag to 0 (e.g. "keep going!")
total_cut = 0;  % The total cut distance is set to zero
working_vertices = vertices;  % The vertices we are now using are the starting vertices

% Loop until the stop flag is set, e.g. loop "inward" to calculate the
% skeleton
while 0 == flag_stop_loop
    % Save the current iteration's results
    new_vertices{iteration} = working_vertices; %#ok<AGROW>
    cut_distance(iteration,1) = total_cut; %#ok<AGROW>

    % Check how many vertices we have
    Nvertices = length(working_vertices(:,1));
    if 2==Nvertices  % If 2, then no way to project, since this is the same point - so this needs to be last iteration
        new_projection_vectors{iteration} = [0 0; 0 0]; %#ok<AGROW>
        flag_stop_loop = 1;
    else % Need to calculate inward vector projection
        % Find the unit vectors that point inward from each vertex point.
        % While at it, also pull out the half-angles (half of each vertex's
        % internal angle), the edge distance from vertex to vertex, and the
        % unit vectors from vertex to vertex. The last 2 outputs are used
        % to calculate the projection location inward, after we find
        % intersection distances, to find the actual intersection points.
        if flag_do_debug  % Show what is happening
            [vector_direction_of_unit_cut, ...
                half_angles,...
                distances_vertex_to_vertex,...
                unit_vectors_vertex_to_vertex] = ...
                INTERNAL_fcn_findUnitDirectionVectors(working_vertices,fig_for_debug);
        else % Dont show what is happening
            [vector_direction_of_unit_cut, ...
                half_angles,...
                distances_vertex_to_vertex,...
                unit_vectors_vertex_to_vertex] = ...
                INTERNAL_fcn_findUnitDirectionVectors(working_vertices);
        end

        % Save the results into the projection vectors, being sure to
        % repeat the first row to last to match the points.
        new_projection_vectors{iteration} = [vector_direction_of_unit_cut; vector_direction_of_unit_cut(1,:)] ; %#ok<AGROW>

        % Next, do we need to find where the points move?
        if 3==Nvertices % If 3, then this is a line segment with only 2 points and only need to average points.


            % Fill in values for last iteration, which will just be the average
            % of the last points remaining (the first two rows of points). Note
            % that, since this is a single point, need to repeat it twice since
            % first point must match the last point.
            iteration = iteration + 1;
            new_vertices{iteration} = [mean(working_vertices(1:2,:),1); mean(working_vertices(1:2,:),1)]; %#ok<AGROW>

            % Calculate the final cut distance using the first row to represent
            % the last point.
            last_cut_dist = sum((new_vertices{iteration}(1,:) - working_vertices(1,:)).^2,2).^0.5; % Calculate this last cut distance
            cut_distance(iteration) = total_cut+last_cut_dist; %#ok<AGROW>

            % Check that the final cut distance is as expected, within a
            % tolerance that grows with the size of the shape. The
            % prediction comes from the starting shape alone, by a
            % different method (largest inscribed circle), so a mismatch
            % points to an error in the loop above (VertexSkeleton B029)
            predicted_cut = fcn_INTERNAL_predictFinalCut(vertices);
            shapeSize = max(max(vertices,[],1) - min(vertices,[],1));
            if ~isnan(predicted_cut) && abs(cut_distance(iteration) - predicted_cut) > 1E-9*max(1,shapeSize)
                st = dbstack;
                warning('Within function: %s, in file: %s',st(1).name,st(1).file);
                warning('The predicted cut distance of %f does not match actual cut distance, %f. The results may be in error.\n',predicted_cut,cut_distance(iteration));
            end
            new_projection_vectors{iteration} = [0 0; 0 0]; %#ok<AGROW>

            flag_stop_loop = 1;
        else  % More than 2 points, so need to shrink inward

            % Find the projection points. To do this, we use the half-angle
            % results, do some trig (see documentation), then figure out where
            % on each edge of the polytope the projection of the sides inward
            % would "hit" each other at the same location as they would hit the
            % vertex, when the edges meet. We call this the "projection point"
            % since this is where we want to project the edges inward to
            % calculate the intersections of edges with each other and the
            % vertex simultaneously.
            looped_half_angles = [half_angles; half_angles(1)]; %These are all the half-angles
            theta2s = looped_half_angles(2:end); % These are the half angles from point N+1
            theta1s = looped_half_angles(1:end-1); % These are the half angles from point N

            % Calculate A and L1 values (see documentation)
            A = tan(theta2s)./tan(theta1s);
            L1 = distances_vertex_to_vertex.*(A./(A+1));
            projection_points = working_vertices(1:end-1,:) + L1.*unit_vectors_vertex_to_vertex;

            if flag_do_debug
                % The debug figure's current axes (new axes if it has
                % none), given to every debugging plot call below
                debugFigHandle = figure(fig_for_debug);
                debugAxesHandle = get(debugFigHandle,'CurrentAxes');
                if isempty(debugAxesHandle)
                    debugAxesHandle = axes('Parent',debugFigHandle);
                end
                grid(debugAxesHandle,'on');
                grid(debugAxesHandle,'minor');
                hold(debugAxesHandle,'on');
                axis(debugAxesHandle,'equal');

                plot(debugAxesHandle,projection_points(:,1),projection_points(:,2),'b.','Markersize',20);
            end

            % We next rotate the unit vectors from one corner to another by 90
            % degrees, and starting from the projection point, move inward by
            % Lcut. This predicts the intersection points of adjacent vertices.
            % Thus, these points predect the shape of the polytope once the
            % vertices first merge.
            Lcuts = distances_vertex_to_vertex.*tan(theta1s).*tan(theta2s)./(tan(theta1s)+tan(theta2s));
            projection_directions = unit_vectors_vertex_to_vertex*[0 1; -1 0]; % Rotate by 90 degrees so that the direction is orthogonal
            intersection_points = projection_points + Lcuts.*projection_directions;

            if flag_do_debug
                plot(debugAxesHandle,intersection_points(:,1),intersection_points(:,2),'g.','Markersize',20);
                % this could be used to find interior vertex normal vectors
            end

            % Find the tightest cut that is possible, and use this to update
            % the total cut. Only the smallest shrink distance should be used
            % since this is the first internal "new" polytope created once the
            % previous one is shrunk.
            min_cut = min(Lcuts);
            total_cut = total_cut + min_cut;

            %% Merge points together, if they are close to each other
            % The minimum cut distance defines how far we can cut inward before
            % vertices merge. The indices that merge have to have the same cut
            % distance and they have follow one after the other. So we search
            % for vertices that have both properties - these will have to be
            % merged (which causes a loss of vertices in the shrunk polytope).

            % Sort by the cut size, finding the cuts that are nearly exactly
            % the same cut length
            indices_repeated = find(Lcuts<(min_cut+1E5*eps));

            % Tag the vertices that are merged
            all_indices = (1:Nvertices)';
            indices_following = indices_repeated+1;
            % indices_following = mod(indices_repeated,Nvertices-1)+1;

            vertices_merged = union(indices_repeated,indices_following);
            vertices_not_merged = ~ismember(all_indices(1:end-1),vertices_merged);

            % Associate the indices with the repeats. This is done by saying
            % that any that is a "following" index should have the same value
            % as the one prior to it.
            for ith_repeat = 1:length(indices_following)
                current_index = indices_following(ith_repeat);
                all_indices(current_index) = all_indices(current_index-1);
            end

            % Check for the rollover condition, since the last point is first
            % point. In other words, the for loop above won't catch the
            % situation where the last value is the "previous" value to the
            % first value
            if all_indices(end)~=Nvertices
                first_indices = all_indices==1;
                all_indices(first_indices) = all_indices(end);
            end

            % Crop back all indices to avoid rollover end point. At this point,
            % all the vertices merged are indexed only from 1 to N-1 (in other
            % words, the polytope must shrink by at least one vertex).
            all_indices = all_indices(1:(Nvertices-1),:);
            vertices_merged = vertices_merged(vertices_merged<Nvertices);

            % Calculate the movements of the vertices, e.g. map old vertices to
            % where the new ones are located
            moved_vertex_locations = intersection_points;
            moved_vertex_locations(vertices_merged,:) = intersection_points(all_indices(vertices_merged),:);
            moved_vertex_locations(vertices_not_merged,:) = ...
                working_vertices(vertices_not_merged,:)+...
                vector_direction_of_unit_cut(vertices_not_merged,:)*min_cut;

            if flag_do_debug
                plot(debugAxesHandle,moved_vertex_locations(:,1),moved_vertex_locations(:,2),'r.','Markersize',20);
            end

            % Group unique unit_direction_of_cut vectors
            unique_new_points = unique(indices_repeated);
            for ith_unique = 1:length(unique_new_points)
                current_point = unique_new_points(ith_unique);
                vertices_same = all_indices==current_point;
                vector_direction_of_unit_cut(current_point,:) = ...
                    mean(vector_direction_of_unit_cut(vertices_same,:),1);
            end

            % Move the vertices
            moved_vertices = [];
            moved_unit_vectors = [];
            for ith_vertex = 1:(Nvertices-1)
                if all_indices(ith_vertex)==ith_vertex
                    moved_vertices = [moved_vertices; moved_vertex_locations(ith_vertex,:)]; %#ok<AGROW>
                    moved_unit_vectors = [moved_unit_vectors; vector_direction_of_unit_cut(ith_vertex,:)];                 %#ok<AGROW>
                end
            end

            % Assign new vertices, remembering to wrap around
            working_vertices = [moved_vertices; moved_vertices(1,:)];

        end % Ends if-statement check if only 3 vertices, or more
    end % Ends Nvertices if statement
    iteration = iteration+1;

end % Ends while loop

% The cut at which no area is left: the one after the last shape with three
% or more corners (four rows, the first corner being repeated)
flagHasArea = cellfun(@(theseVertices) size(theseVertices,1)>3, new_vertices(:)');
flatCut = cut_distance(min(max([0 find(flagHasArea)])+1, length(cut_distance)));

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
    fcn_VSkel_plotVertexSkeleton_2DConvex(new_vertices, new_projection_vectors, cut_distance,figNum);
end % Ends flag_do_plot if statement

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % ends fucntion fcn_VSkel_polytopeFindVertexSkeleton_2DConvex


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


function [...
    vector_direction_of_unit_cut, ...
    half_angles,...
    distances_vertex_to_vertex,...
    unit_vectors_vertex_to_vertex] = ...
    INTERNAL_fcn_findUnitDirectionVectors(vertices,varargin)
% find the vector_direction_of_unit_cut to use out of each vertex point,
% e.g. the direction and distance needed to move each point, given a
% unit edge cut

% Revision History:
% 2021_08_06 - S. Brennan
% -- first write of code

% TO DO
% -- none

%% Debugging and Input checks
flag_check_inputs = 1; % Set equal to 1 to check the input arguments
flag_do_plot = 0;      % Set equal to 1 for plotting
flag_do_debug = 0;     % Set equal to 1 for debugging

if flag_do_debug
    fig_for_debug = 5168;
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
    % Are there the right number of inputs?
    if nargin < 1 || nargin > 2
        error('Incorrect number of input arguments')
    end

    % Check the vertices input
    fcn_VSkel_checkInput(...
        vertices, '2column_of_numbers');

end


% Does user want to show the plots?
if  2 == nargin
    fig_num = varargin{end};
    flag_do_plot = 1;
else
    if flag_do_debug
        fig_for_debug = 1595;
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


% Calculate the angles. There will be 1 less angle than vertices, since
% last vertex is repeated
[angles, in_vectors, out_vectors] = fcn_VSkel_polytopeFindVertexAngles(...
    vertices);

% Confirm that all angles are positive
if ~all(angles>=0)
    error('All vertices must be organized counter-clockwise, e.g. with positive cross-products');
end

% Do preliminary calculations to determine distances and internal angles
internal_angles = pi - angles;
half_angles = internal_angles/2; % used to calculate distance to move the point
scale_factor = 1./sin(half_angles); % distance needed to move each point, given a unit edge cut

% find projection vectors pointing toward each new vertex
mean_vectors = (out_vectors-in_vectors)/2;
length_mean_vectors = sum(mean_vectors.^2,2).^0.5;
unit_direction_of_cut = mean_vectors./length_mean_vectors;

% find distances and unit vectors from vertex to vertex
difference_vertex_to_vertex = vertices(2:end,:)-vertices(1:end-1,:);
distances_vertex_to_vertex = sum(difference_vertex_to_vertex.^2,2).^0.5;
unit_vectors_vertex_to_vertex = difference_vertex_to_vertex./distances_vertex_to_vertex;

vector_direction_of_unit_cut = unit_direction_of_cut.*scale_factor;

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
    % The figure's current axes (new axes if it has none). Every plotting
    % call below is given this axes handle, so nothing can land in another
    % figure
    figHandle = figure(fig_num);
    axesHandle = get(figHandle,'CurrentAxes');
    if isempty(axesHandle)
        axesHandle = axes('Parent',figHandle);
    end
    grid(axesHandle,'on');
    grid(axesHandle,'minor');
    hold(axesHandle,'on');
    axis(axesHandle,'equal');

    % Plot the polytope in red
    plot(axesHandle,vertices(:,1),vertices(:,2),'r-','Linewidth',2);

    % Find size of vertices
    size = max(max(vertices)) - min(min(vertices));
    nudge = size*0.003;

    % Number the midpoints of vertices with distances
    midpoints = (vertices(2:end,:)+vertices(1:end-1,:))/2;
    for ith_midpoint = 1:length(midpoints(:,1))
        text(axesHandle,midpoints(ith_midpoint,1)+nudge,midpoints(ith_midpoint,2),...
            sprintf('%.2f',distances_vertex_to_vertex(ith_midpoint)));
    end

    % Label the vertices with their angles
    for ith_angle = 1:length(angles(:,1))
        ith_vertex = ith_angle;
        text(axesHandle,vertices(ith_vertex,1)+nudge,vertices(ith_vertex,2),...
            sprintf('%.0d = %.0f deg',ith_vertex, angles(ith_angle,1)*180/pi));
    end

    % Draw the unit vectors in the cut direction
    quiver(axesHandle,vertices(1:end-1,1),vertices(1:end-1,2),unit_direction_of_cut(:,1),unit_direction_of_cut(:,2),0);
    % this could give interior vertex normal vectors
    % Draw the unit vectors in the vertex direction
    quiver(axesHandle,vertices(1:end-1,1),vertices(1:end-1,2),unit_vectors_vertex_to_vertex(:,1),unit_vectors_vertex_to_vertex(:,2),0);
    % this could give interior vertex normal vectors
end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends INTERNAL_fcn_findUnitDirectionVectors


%% fcn_INTERNAL_predictFinalCut
function predicted_cut = fcn_INTERNAL_predictFinalCut(vertices)
% Predicts the final cut of a convex polytope from its starting vertices
% alone (VertexSkeleton B029). As all walls move inward, they first meet at
% a cut equal to r, the radius of the largest circle that fits inside. What
% is left then is the set of centres of such circles: one point, or a line
% segment between two parallel walls. By this library's rule, a segment
% then shrinks to its middle, which takes a further cut of half its length
% L. So the final cut is r + L/2.
%
% The largest circle touches three walls (or two parallel walls and a
% third), so r is found by trying every three walls: the point equally far
% from all three, kept if it is inside all the other walls. Returns NaN if
% the polytope has fewer than three walls.
%
% vertices: N x 2, counter-clockwise, first vertex repeated at the end.

startPoints = vertices(1:end-1,:);
edgeVectors = vertices(2:end,:) - startPoints;
edgeLengths = sum(edgeVectors.^2,2).^0.5;
keep = edgeLengths > 0;
startPoints = startPoints(keep,:);
edgeVectors = edgeVectors(keep,:)./edgeLengths(keep);
Nwalls = length(startPoints(:,1));
if Nwalls < 3
    predicted_cut = NaN;
    return
end

% Inward unit normals (the left side of each wall, for counter-clockwise
% order) and each wall's offset, so a point x is inside wall i when
% normals(i,:)*x' - offsets(i) >= 0, and that value is its distance from
% the wall
shapeSize = max(max(vertices,[],1) - min(vertices,[],1));
tolerance = 1E-9*max(1,shapeSize);
normals = [-edgeVectors(:,2) edgeVectors(:,1)];
offsets = sum(normals.*startPoints,2);

% Try every three walls
best_r = -inf;
best_centre = [NaN NaN];
wallTriples = nchoosek(1:Nwalls,3);
for ith_triple = 1:length(wallTriples(:,1))
    thisTriple = wallTriples(ith_triple,:);
    % Solve normals*x - r = offsets for the three walls
    A = [normals(thisTriple,:) -ones(3,1)];
    if abs(det(A)) < 1E-12
        continue % no single point equally far from these three walls
    end
    solution = A\offsets(thisTriple);
    centre = solution(1:2)';
    r = solution(3);
    distancesToWalls = normals*centre' - offsets;
    if r > best_r && all(distancesToWalls >= r - tolerance)
        best_r = r;
        best_centre = centre;
    end
end
if ~isfinite(best_r)
    predicted_cut = NaN;
    return
end

% The walls the circle touches. If two of them face each other (opposite
% normals), the centres form a segment along them: find its two ends. (The
% centre found above may be at one end of that segment, where it also
% touches other walls, so those are not checked.)
distancesToWalls = normals*best_centre' - offsets;
touchingNormals = normals(abs(distancesToWalls - best_r) <= tolerance,:);
dotProducts = touchingNormals*touchingNormals';
[firstWall, ~] = find(dotProducts < -1 + 1E-9, 1);
segmentLength = 0;
if ~isempty(firstWall)
    direction = [-touchingNormals(firstWall,2) touchingNormals(firstWall,1)];
    % Along best_centre + t*direction, wall i stays at least best_r away
    % while slope(i)*t >= best_r - distancesToWalls(i)
    slopes = normals*direction';
    limits = (best_r - distancesToWalls)./slopes;
    tMax = min(limits(slopes < -1E-12));
    tMin = max(limits(slopes > 1E-12));
    segmentLength = tMax - tMin;
end

predicted_cut = best_r + segmentLength/2;

end % Ends fcn_INTERNAL_predictFinalCut

