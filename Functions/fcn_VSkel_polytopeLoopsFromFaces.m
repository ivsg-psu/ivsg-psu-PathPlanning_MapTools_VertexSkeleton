function loops = fcn_VSkel_polytopeLoopsFromFaces(Vertices, Faces, options)
% fcn_VSkel_polytopeLoopsFromFaces
% Chains a list of edges (faces) into closed loops of vertices. This is
% the inverse of fcn_VSkel_polytopeFacesFromLoops, for code that needs the
% vertices of each loop in order (to fill a shape, or to measure along its
% outline): loops -> faces -> loops gives back the same loops, with the
% same start vertex and order.
%
% FORMAT:
%
%       loops = fcn_VSkel_polytopeLoopsFromFaces(Vertices, Faces, (FigNum=figNum))
%
%      The optional input is given as a Name=Value pair after the required
%      inputs.
%
% INPUTS:
%
%      Vertices: a V-by-2 matrix, one row per vertex, as in each piece of
%      the vertex skeleton (vertexSkeleton(depth).polytope(k).Vertices).
%
%      Faces: an E-by-2 matrix of vertex numbers (rows of Vertices), one
%      row per edge, [start end], with the inside on the left of the edge
%      (vertexSkeleton(depth).polytope(k).Faces). Every vertex that starts
%      an edge must also end one, so that the edges close into loops. An
%      empty Faces, zeros(0,2), is allowed.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot the loops, each with its number
%      at its first vertex. If empty (the default), no plot is made. If set
%      to -1, skips any input checking or debugging, and makes no plot.
%
% OUTPUTS:
%
%      loops: a 1-by-L cell array of closed loops, each an (N+1)-by-2
%      matrix whose last row repeats its first. The loops come in the
%      order of their lowest-numbered vertex, and each starts at that
%      vertex. A vertex that is in no edge is a point, [a; a]; the two
%      edges [1 2; 2 1] give the line segment [a; b; a].
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_VSkel_polytopeLoopsFromFaces for a full test suite.
%
% This function was written on 2026_12_13 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - wrote the code, for the vertices-and-faces output form of the vertex
%   % skeleton (VertexSkeleton W010, Q025 A, D016)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - IVSG function template v1.1 line; the plot already gave its axes
%   % handle to every plotting call, so nothing else changed
%   % (VertexSkeleton W030, Q090 A)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TO-DO lists the lines no test runs (coverage, VertexSkeleton W014); no code changed

% TO-DO:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu
% - 2D edges only; in 3D a face is a polygon, not an edge
% - Not run by any test (coverage 2026-12-15, W014): lines 111-113, 223 (debug printing); left as they are


% Declare the inputs. This block only names the inputs and sets the
% option defaults: it has no class, size, or validator checks, so it
% adds little time to each call. The real input checks are in the
% gated section below, which can be skipped with FigNum=-1 or with
% the MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS environment variable.
arguments
    Vertices
    Faces
    options.FigNum = []   % Figure to plot in; [] for no plot, -1 for fast mode
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the FigNum option is given
% a value of -1, which is not a valid figure number.
flag_max_speed = 0; % The default. This runs code with all error checking
if isequal(options.FigNum,-1)
    flag_do_debug = 0; % Flag to plot the results for debugging
    flag_check_inputs = 0; % Flag to perform input checking
    flag_max_speed = 1;
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; % Flag to plot the results for debugging
    flag_check_inputs = 1; % Flag to perform input checking
    MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS");
    MATLABFLAG_VSKEL_FLAG_DO_DEBUG = getenv("MATLABFLAG_VSKEL_FLAG_DO_DEBUG");
    if ~isempty(MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VSKEL_FLAG_DO_DEBUG)
        flag_do_debug = str2double(MATLABFLAG_VSKEL_FLAG_DO_DEBUG);
        flag_check_inputs  = str2double(MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS);
    end
end

% flag_do_debug = 1;

if flag_do_debug % If debugging is on, print on entry/exit to the function
    st = dbstack; %#ok<*UNRCH>
    fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
    debug_figNum = 999978; %#ok<NASGU>
else
    debug_figNum = []; %#ok<NASGU>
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

        % Check the Vertices input: xy points, 2 columns
        if ~isnumeric(Vertices) || size(Vertices,2)~=2
            error('Vertices must be a matrix of xy points with 2 columns.');
        end

        % Check the Faces input: 2 columns of whole numbers, each a row of
        % Vertices
        if ~isnumeric(Faces) || size(Faces,2)~=2 || any(Faces(:)~=round(Faces(:))) ...
                || any(Faces(:)<1) || any(Faces(:)>size(Vertices,1))
            error('Faces must have 2 columns, [start end], each a vertex number from 1 to %.0f (the rows of Vertices).', size(Vertices,1));
        end
    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed)
    if ~isempty(options.FigNum) % Did the user NOT give an empty figure number?
        figNum = options.FigNum;
        flag_do_plots = 1;
    end
end

%% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Nvertices = size(Vertices,1);
flag_edgeIsUsed = false(size(Faces,1),1);    % edges already put into a loop
flag_vertexInAnEdge = false(Nvertices,1);    % vertices that start or end an edge
flag_vertexInAnEdge(Faces(:)) = true;

loops = cell(1,0);
for ith_vertex = 1:Nvertices
    if ~flag_vertexInAnEdge(ith_vertex)
        % A vertex in no edge is a point: the loop [a; a]
        loops{end+1} = Vertices([ith_vertex ith_vertex],:); %#ok<AGROW>
        continue;
    end

    % Start a loop at each edge leaving this vertex that is not yet used
    % (usually there is one, or none if an earlier loop went through here)
    thisEdge = find(Faces(:,1)==ith_vertex & ~flag_edgeIsUsed, 1);
    while ~isempty(thisEdge)
        % Walk from edge to edge until the walk comes back to the start
        loopVertexNumbers = ith_vertex;
        flag_edgeIsUsed(thisEdge) = true;
        nextVertex = Faces(thisEdge,2);
        while nextVertex~=ith_vertex
            loopVertexNumbers(end+1) = nextVertex; %#ok<AGROW>
            thisEdge = find(Faces(:,1)==nextVertex & ~flag_edgeIsUsed, 1);
            if isempty(thisEdge)
                error('The faces do not close into loops: no unused edge leaves vertex %.0f.', nextVertex);
            end
            flag_edgeIsUsed(thisEdge) = true;
            nextVertex = Faces(thisEdge,2);
        end

        % Close the loop by repeating its first vertex at the end
        loops{end+1} = Vertices([loopVertexNumbers ith_vertex],:); %#ok<AGROW>

        thisEdge = find(Faces(:,1)==ith_vertex & ~flag_edgeIsUsed, 1);
    end
end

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
if flag_do_plots
    fcn_INTERNAL_plotLoops(figNum, loops);
end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function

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

%% fcn_INTERNAL_plotLoops
function fcn_INTERNAL_plotLoops(figNum, loops)
% Draws each loop as a line with dots at its vertices, in its own colour,
% with the loop's number at its first vertex
figHandle = figure(figNum);
axesHandle = get(figHandle,'CurrentAxes');
if isempty(axesHandle)
    axesHandle = axes('Parent',figHandle);
end
hold(axesHandle,'on');
grid(axesHandle,'on');
axis(axesHandle,'equal');

for ith_loop = 1:numel(loops)
    thisLoop = loops{ith_loop};
    lineHandle = plot(axesHandle, thisLoop(:,1), thisLoop(:,2), '.-', 'LineWidth', 1.5, 'MarkerSize', 20);
    text(axesHandle, thisLoop(1,1), thisLoop(1,2), sprintf('  loop %.0f',ith_loop), ...
        'Color', get(lineHandle,'Color'));
end
xlabel(axesHandle,'X [m]');
ylabel(axesHandle,'Y [m]');
end % Ends fcn_INTERNAL_plotLoops
