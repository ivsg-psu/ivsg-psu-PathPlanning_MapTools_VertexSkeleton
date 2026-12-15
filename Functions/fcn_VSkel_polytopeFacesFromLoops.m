function [Vertices, Faces] = fcn_VSkel_polytopeFacesFromLoops(loops, options)
% fcn_VSkel_polytopeFacesFromLoops
% Turns closed loops of vertices into a list of vertices and a list of
% faces (edges). This is the form in which fcn_VSkel_polytopeFindVertexSkeleton
% returns each piece of a shape: one list of vertices, and one row per edge
% saying which two vertices it joins. A hole is just more edges.
%
% Each vertex is listed once for each loop it is in. Two vertices at the
% same place are never merged: where a shape splits or joins, two vertices
% can sit at one point and still belong to different edges.
%
% The inverse is fcn_VSkel_polytopeLoopsFromFaces: loops -> faces -> loops
% gives back the same loops, with the same start vertex and order.
%
% FORMAT:
%
%       [Vertices, Faces] = fcn_VSkel_polytopeFacesFromLoops(loops, (FigNum=figNum))
%
%      The optional input is given as a Name=Value pair after the required
%      input.
%
% INPUTS:
%
%      loops: one closed loop, or a cell array of closed loops. A closed
%      loop is an (N+1)-by-2 matrix of xy points whose last row repeats the
%      first, for N vertices. Outer loops run counter-clockwise and holes
%      clockwise, so that the inside is always on the left of each edge.
%      Two special loops are allowed:
%         a point:        [a; a]      (2 rows, N = 1)
%         a line segment: [a; b; a]   (3 rows, N = 2)
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot the edges (as arrows) and the
%      vertex numbers. If empty (the default), no plot is made. If set to
%      -1, skips any input checking or debugging, and makes no plot.
%
% OUTPUTS:
%
%      Vertices: a V-by-2 matrix, one row per vertex, loop after loop in
%      the order given (the repeated last row of each loop is left out).
%
%      Faces: an E-by-2 matrix of vertex numbers (rows of Vertices), one
%      row per edge, [start end], with the inside on the left of the edge.
%      For a loop of N vertices (N of 2 or more) the edges are [1 2; 2 3;
%      ...; N 1], counted from that loop's first vertex. A point has no
%      edge; a line segment has the two edges [1 2; 2 1].
%
%      For example, the 10 x 5 rectangle with a hole from 4 to 6 in x and
%      1 to 4 in y:
%         loops = {[0 0; 10 0; 10 5; 0 5; 0 0], [4 1; 4 4; 6 4; 6 1; 4 1]};
%         Vertices = [0 0; 10 0; 10 5; 0 5; 4 1; 4 4; 6 4; 6 1]
%         Faces    = [1 2; 2 3; 3 4; 4 1; 5 6; 6 7; 7 8; 8 5]
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_VSkel_polytopeFacesFromLoops for a full test suite.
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
% - 2D loops only; in 3D a face is a polygon, not an edge
% - Not run by any test (coverage 2026-12-15, W014): lines 124-126, 235 (debug printing); left as they are


% Declare the inputs. This block only names the inputs and sets the
% option defaults: it has no class, size, or validator checks, so it
% adds little time to each call. The real input checks are in the
% gated section below, which can be skipped with FigNum=-1 or with
% the MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS environment variable.
arguments
    loops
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

% A single loop is treated as a cell array of one loop
if ~iscell(loops)
    loops = {loops};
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

        % Check the loops input: each loop has 2 columns, at least 2 rows,
        % and its last row repeats its first
        for ith_loop = 1:numel(loops)
            thisLoop = loops{ith_loop};
            if ~isnumeric(thisLoop) || size(thisLoop,2)~=2 || size(thisLoop,1)<2
                error('Loop %.0f must be a matrix of xy points with 2 columns and at least 2 rows.', ith_loop);
            end
            if ~isequal(thisLoop(1,:), thisLoop(end,:))
                error('Loop %.0f is not closed: its last row must repeat its first row.', ith_loop);
            end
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

% How many vertices each loop has: its rows, less the repeated last row
Nloops = numel(loops);
NverticesEachLoop = zeros(Nloops,1);
for ith_loop = 1:Nloops
    NverticesEachLoop(ith_loop) = size(loops{ith_loop},1) - 1;
end

% A point (1 vertex) has no edge; every other loop has one edge per vertex
NedgesEachLoop = NverticesEachLoop;
NedgesEachLoop(NverticesEachLoop<2) = 0;

% Fill the two lists, loop after loop
Vertices = zeros(sum(NverticesEachLoop),2);
Faces    = zeros(sum(NedgesEachLoop),2);
NverticesSoFar = 0;
NedgesSoFar    = 0;
for ith_loop = 1:Nloops
    Nvertices = NverticesEachLoop(ith_loop);

    % This loop's vertices, without the repeated last row
    vertexNumbers = NverticesSoFar + (1:Nvertices)';
    Vertices(vertexNumbers,:) = loops{ith_loop}(1:Nvertices,:);

    % Its edges: each vertex to the next, and the last back to the first
    if NedgesEachLoop(ith_loop)>0
        edgeNumbers = NedgesSoFar + (1:Nvertices)';
        Faces(edgeNumbers,:) = [vertexNumbers, circshift(vertexNumbers,-1)];
        NedgesSoFar = NedgesSoFar + Nvertices;
    end
    NverticesSoFar = NverticesSoFar + Nvertices;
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
    fcn_INTERNAL_plotVerticesAndFaces(figNum, Vertices, Faces);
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

%% fcn_INTERNAL_plotVerticesAndFaces
function fcn_INTERNAL_plotVerticesAndFaces(figNum, Vertices, Faces)
% Draws each edge as an arrow from its start to its end (the inside is on
% the left of each arrow), each vertex as a dot, and each vertex's number
% beside it
figHandle = figure(figNum);
axesHandle = get(figHandle,'CurrentAxes');
if isempty(axesHandle)
    axesHandle = axes('Parent',figHandle);
end
hold(axesHandle,'on');
grid(axesHandle,'on');
axis(axesHandle,'equal');

% The vertices, as dots
plot(axesHandle, Vertices(:,1), Vertices(:,2), 'k.', 'MarkerSize', 20);

% The edges, as arrows
if ~isempty(Faces)
    edgeStarts = Vertices(Faces(:,1),:);
    edgeVectors = Vertices(Faces(:,2),:) - edgeStarts;
    quiver(axesHandle, edgeStarts(:,1), edgeStarts(:,2), edgeVectors(:,1), edgeVectors(:,2), 0, ...
        'Color', [0 0.25 0.6], 'LineWidth', 1.5, 'MaxHeadSize', 0.1);
end

% The vertex numbers, nudged a little so they do not sit on the dots
sizePlot = max([max(Vertices,[],1)-min(Vertices,[],1), 1]);
nudge = 0.02*sizePlot;
for ith_vertex = 1:size(Vertices,1)
    text(axesHandle, Vertices(ith_vertex,1)+nudge, Vertices(ith_vertex,2)+nudge, sprintf('%.0f',ith_vertex));
end
xlabel(axesHandle,'X [m]');
ylabel(axesHandle,'Y [m]');
end % Ends fcn_INTERNAL_plotVerticesAndFaces
