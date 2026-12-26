function [nodes, edges, keptEdges, clearances] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, options)
% fcn_VSkel_pruneVertexSkeleton
% Turns a vertex skeleton into a graph (points joined by straight paths)
% and prunes its dead-end branches. A dead-end branch starts at a point
% where only one path ends (for example, a corner of the outline, where a
% vertex starts moving) and runs to the first point where three or more
% paths meet. Removing these branches, again and again, leaves the loops
% of the skeleton: for a shape with holes, the loops that run around each
% hole, half way between the hole and the walls around it. In a building
% with pillars this is the "walkway": the centermost path around the
% pillars (Sean, D023).
%
% FORMAT:
%
%       [nodes, edges, keptEdges, clearances] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, ...
%           (Levels=levels), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order. Any option not given takes its default.
%
% INPUTS:
%
%      cut_distance: an M x 1 array of the cut distances where the
%      skeleton changes, starting at 0, as given by
%      fcn_VSkel_polytopeFindVertexSkeleton
%
%      vertexSkeleton: the skeleton structure, with one entry per cut
%      distance, as given by fcn_VSkel_polytopeFindVertexSkeleton. Each
%      vertexSkeleton(depth).polytope(k) needs the fields Vertices, Faces
%      and vector_direction_of_unit_cut. At depth d, vertex r moves in a
%      straight line from Vertices(r,:) to
%         Vertices(r,:) + vector_direction_of_unit_cut(r,:)*(cut_distance(d+1)-cut_distance(d))
%      and each such straight piece becomes one edge of the graph.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      Levels: how many times the dead-end branches are pruned. Each time,
%      every branch that has a dead end at that moment is removed, all at
%      once. Levels=1 removes only the branches that are dead ends in the
%      full skeleton (Sean's "level 1 branches"); Levels=2 then removes
%      the branches that became dead ends; Levels=0 removes nothing.
%      Default is Inf: prune until no dead end is left. What is left is
%      then made only of loops (in graph terms, the 2-core of the graph:
%      every point touches at least two kept paths). This default gives
%      the walkway around the holes of a shape, which is what the pruning
%      is for.
%
%      NOTE: a shape WITHOUT holes has a skeleton with no loops (a tree),
%      so Levels=Inf removes every edge: keptEdges is all false. For such
%      a shape, use a finite Levels; for example, for a rectangle,
%      Levels=1 removes the four corner branches and keeps its middle
%      line.
%
%      FigNum: a figure number to plot the results in: the outline of the
%      shape (black), the full skeleton (thin, gray) and the kept edges
%      (thick, orange). Default is [] (no plot). If set to -1, skips the
%      option checks and debugging, and plots nothing. The check of
%      cut_distance always runs (in the arguments block).
%
% OUTPUTS:
%
%      nodes: an N x 2 array of the points of the graph, one row per
%      point: where a vertex path starts or ends. Points closer together
%      than 1e-10 times the size of the shape (the largest extent of its
%      vertices) are one node, the same tolerance the skeleton itself uses
%      (D021).
%
%      edges: an E x 4 array, one row per edge (a straight piece of one
%      vertex's path): [startNode endNode startCut endCut]. startNode and
%      endNode are rows of nodes; the vertex moves from startNode to
%      endNode. startCut and endCut are the cut distances at the two ends.
%      They are NOT always how far the ends are from the nearest wall. After
%      two parallel walls meet, the cut keeps growing along the line they
%      leave, while the distance to the walls stays the same (B034): the cut
%      is too large. Past an inward corner of the shape (a pillar's corner,
%      for example) the corner itself is nearest, and it is further away
%      than the cut (B041): the cut is too small. For the distance, use
%      clearances. Paths of length 0 (a vertex that does not move) are left
%      out, and if two vertices travel the same piece, it is one edge.
%
%      keptEdges: an E x 1 logical array, true for the edges kept after
%      the pruning.
%
%      clearances: an E x 2 array, one row per edge: [startClearance
%      endClearance], how far each end is from the nearest wall of the
%      original shape, holes included. This is the radius of the disk that
%      fits there. For example, a 4 x 1 rectangle ends at a cut of 2, but
%      its middle is 0.5 from its walls. These are the distances at the
%      two ends: a path that passes a corner can be a little closer to it
%      in between. Found only when asked for.
%
% DEPENDENCIES:
%
%      fcn_VSkel_checkInput
%
% EXAMPLES:
%
%       % The walkway around the pillars of the showcase warehouse
%       loops = fcn_VSkel_loadTestShape('showcase warehouse');
%       [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
%       [nodes, edges, keptEdges] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, FigNum=1);
%
%       See the script:
%       script_test_fcn_VSkel_pruneVertexSkeleton for a full test suite.
%
% This function was written on 2026_12_13 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - wrote the code: the skeleton as a graph, and pruning of dead-end
%   % branches, to show the walkway around the pillars of a warehouse
%   % (VertexSkeleton W016, D023)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - IVSG function template v1.1 line; the plot already gave its axes
%   % handle to every plotting call, so nothing else changed
%   % (VertexSkeleton W030, Q090 A)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TO-DO lists the lines no test runs (coverage, VertexSkeleton W014); no code changed
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - cut_distance is checked in the arguments block by fcn_VSkel_checkInput
%   % (always), not by DebugTools; the library needs no other repo
%   % (VertexSkeleton W041, D053)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new fourth output, clearances: the true distance to the nearest wall.
%   % The header no longer calls the cuts the clearances (B034, Q145 A)
% - clearances is the distance to the nearest wall and nothing else. In
%   % release VSkel_2026_12_26 it was the smaller of that and the cut, which
%   % is too small near inward corners, such as those of pillars
%   % (VertexSkeleton B041)

% TO-DO:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu
% - for a shape without holes, Levels=Inf keeps nothing (a tree has no
%   % loop). A "KeepLongest" option could instead keep the longest path
%   % through the tree (or the path of largest clearance), as the main
%   % corridor of a shape without holes
% - a path that crosses another path in the middle (not at an end) is not
%   % split there; in a straight skeleton paths meet only at their ends,
%   % so this is not expected, but it is not checked
% - 2D only
% - Not run by any test (coverage 2026-12-15, W014): lines 167-169, 291 (debug printing); left as they are


% Declare the inputs. cut_distance is checked here, every call (about a
% microsecond). The other inputs are only named, with the option defaults:
% the rest of the checks are in the gated section below, which can be
% skipped with FigNum=-1 or the MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS variable.
arguments
    cut_distance {fcn_VSkel_checkInput(cut_distance,'1column_of_numbers')}
    vertexSkeleton
    options.Levels = Inf   % How many times to prune the dead-end branches
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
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

        % (cut_distance is checked by the arguments block above)

        % Check the vertexSkeleton input: one entry per cut distance
        if ~isstruct(vertexSkeleton) || ~isfield(vertexSkeleton,'polytope') || length(vertexSkeleton)~=length(cut_distance)
            error('vertexSkeleton must be a structure with a polytope field and one entry per cut distance.');
        end
        if ~all(isfield(vertexSkeleton(1).polytope,{'Vertices','Faces','vector_direction_of_unit_cut'}))
            error('Each vertexSkeleton(depth).polytope(k) must have the fields Vertices, Faces and vector_direction_of_unit_cut, as given by fcn_VSkel_polytopeFindVertexSkeleton.');
        end

        % Check the Levels option: one whole number, 0 or more, or Inf
        if ~isnumeric(options.Levels) || ~isscalar(options.Levels) || options.Levels<0 || ...
                (isfinite(options.Levels) && options.Levels~=round(options.Levels))
            error('The Levels option must be one whole number, 0 or more, or Inf.');
        end
    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed)
    temp = options.FigNum;
    if ~isempty(temp) % Did the user NOT give an empty figure number?
        figNum = temp;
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

% Step 1: list every straight piece of every vertex path, as a start
% point, an end point, and the cut distances at its two ends
[pathStarts, pathEnds, pathCuts] = fcn_INTERNAL_listPathPieces(cut_distance, vertexSkeleton);

% Step 2: points closer than the tolerance are one node. The tolerance is
% 1e-10 times the size of the shape, as in the skeleton itself (D021).
allStartVertices = vertcat(vertexSkeleton(1).polytope.Vertices);
if isempty(allStartVertices)
    shapeSize = 1;
else
    shapeSize = max(max(allStartVertices,[],1) - min(allStartVertices,[],1));
    shapeSize = max(shapeSize, realmin);
end
nodeTolerance = 1E-10*shapeSize;
[nodes, edges] = fcn_INTERNAL_buildGraph(pathStarts, pathEnds, pathCuts, nodeTolerance);

% Step 3: prune the dead-end branches, Levels times (or until none is left)
keptEdges = fcn_INTERNAL_pruneBranches(size(nodes,1), edges(:,1:2), options.Levels);

% Step 4: how far each end of each edge is from the nearest original wall
if nargout >= 4
    nodeDistances = fcn_INTERNAL_distanceToOutline(nodes, vertexSkeleton);
    clearances = reshape(nodeDistances(edges(:,1:2)), [], 2);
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
    figHandle = figure(figNum);
    axesHandle = get(figHandle,'CurrentAxes');
    if isempty(axesHandle)
        axesHandle = axes(figHandle);
    end
    hold(axesHandle,'on');

    % The outline of the shape: the edges of the pieces at the first depth
    [outlineX, outlineY] = fcn_INTERNAL_outlineLines(vertexSkeleton);
    outlineHandle = plot(axesHandle, outlineX, outlineY, '-', 'Color', [0 0 0], 'LineWidth', 1.5);

    % The full skeleton, thin and gray
    [skeletonX, skeletonY] = fcn_INTERNAL_edgeLines(nodes, edges(:,1:2));
    skeletonHandle = plot(axesHandle, skeletonX, skeletonY, '-', 'Color', [0.65 0.65 0.65], 'LineWidth', 0.75);

    % The kept edges, thick and orange
    [keptX, keptY] = fcn_INTERNAL_edgeLines(nodes, edges(keptEdges,1:2));
    keptHandle = plot(axesHandle, keptX, keptY, '-', 'Color', [0.9 0.45 0.05], 'LineWidth', 3);

    axis(axesHandle,'equal');
    if isinf(options.Levels)
        levelsText = 'all levels';
    else
        levelsText = sprintf('%d level(s)',options.Levels);
    end
    title(axesHandle, sprintf('Pruned skeleton (%s): %d of %d edges kept', levelsText, sum(keptEdges), length(keptEdges)), 'FontWeight','normal');
    legend(axesHandle, [outlineHandle skeletonHandle keptHandle], {'Outline','Full skeleton','Kept after pruning'}, 'Location','southoutside','Orientation','horizontal');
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

%% fcn_INTERNAL_listPathPieces
function [pathStarts, pathEnds, pathCuts] = fcn_INTERNAL_listPathPieces(cut_distance, vertexSkeleton)
% Lists the straight piece each vertex travels at each depth: from its
% place at the start of the depth to its place at the start of the next.
% The last depth has no next one, so it adds nothing. A piece that has
% finished as a point (no edges) does not move, so it adds nothing either.
Ndepths = length(cut_distance);
startCell = cell(Ndepths,1);
endCell   = cell(Ndepths,1);
cutCell   = cell(Ndepths,1);
for ith_depth = 1:Ndepths-1
    stepThisDepth = cut_distance(ith_depth+1) - cut_distance(ith_depth);
    for ith_polytope = 1:length(vertexSkeleton(ith_depth).polytope)
        thisPolytope = vertexSkeleton(ith_depth).polytope(ith_polytope);
        if isempty(thisPolytope.Faces)
            continue
        end
        Nvertices = size(thisPolytope.Vertices,1);
        startCell{ith_depth} = [startCell{ith_depth}; thisPolytope.Vertices];
        endCell{ith_depth}   = [endCell{ith_depth};   thisPolytope.Vertices + thisPolytope.vector_direction_of_unit_cut*stepThisDepth];
        cutCell{ith_depth}   = [cutCell{ith_depth};   repmat([cut_distance(ith_depth) cut_distance(ith_depth+1)], Nvertices, 1)];
    end
end
pathStarts = vertcat(zeros(0,2), startCell{:});
pathEnds   = vertcat(zeros(0,2), endCell{:});
pathCuts   = vertcat(zeros(0,2), cutCell{:});
end % Ends fcn_INTERNAL_listPathPieces

%% fcn_INTERNAL_buildGraph
function [nodes, edges] = fcn_INTERNAL_buildGraph(pathStarts, pathEnds, pathCuts, nodeTolerance)
% Joins the path ends that are within the tolerance into nodes, and makes
% one edge per path piece. Pieces whose two ends are the same node (a
% vertex that does not move) are left out, and a piece travelled by two
% vertices is kept once.
Npieces = size(pathStarts,1);
if 0==Npieces
    nodes = zeros(0,2);
    edges = zeros(0,4);
    return
end

% Group the points: uniquetol with DataScale=1 treats two points as one
% when both their x and their y differ by at most nodeTolerance
allPoints = [pathStarts; pathEnds];
[nodes, ~, nodeOfPoint] = uniquetol(allPoints, nodeTolerance, 'ByRows', true, 'DataScale', 1);
startNode = nodeOfPoint(1:Npieces);
endNode   = nodeOfPoint(Npieces+1:end);
edges = [startNode endNode pathCuts];

% Leave out the pieces of length 0
edges = edges(edges(:,1)~=edges(:,2),:);

% Keep a piece travelled by two vertices only once (the same two nodes,
% in either order)
[~, firstRows] = unique(sort(edges(:,1:2),2), 'rows', 'stable');
edges = edges(sort(firstRows),:);

% Drop nodes that no edge uses (for example, the place of a vertex that
% did not move), and number the nodes again
usedNodes = unique(edges(:,1:2));
newNumber = zeros(size(nodes,1),1);
newNumber(usedNodes) = 1:length(usedNodes);
nodes = nodes(usedNodes,:);
edges(:,1:2) = reshape(newNumber(edges(:,1:2)), [], 2);
end % Ends fcn_INTERNAL_buildGraph

%% fcn_INTERNAL_pruneBranches
function keptEdges = fcn_INTERNAL_pruneBranches(Nnodes, edgeNodes, Nlevels)
% Prunes the dead-end branches. In each level, every node with exactly one
% kept edge is a dead end; from each, the branch is followed through the
% nodes that have exactly two kept edges, up to the first node with three
% or more (a junction) or to another dead end. All these branches are
% removed at once. This is repeated Nlevels times, or until no dead end is
% left.
Nedges = size(edgeNodes,1);
keptEdges = true(Nedges,1);
if 0==Nedges
    return
end

% For each node, the list of its edges
edgesOfNode = accumarray([edgeNodes(:,1); edgeNodes(:,2)], [(1:Nedges)'; (1:Nedges)'], [Nnodes 1], @(e) {e});

ith_level = 0;
while ith_level < Nlevels
    % How many kept edges each node has
    nodeDegree = accumarray([edgeNodes(keptEdges,1); edgeNodes(keptEdges,2)], 1, [Nnodes 1]);
    deadEnds = find(1==nodeDegree);
    if isempty(deadEnds)
        break
    end

    edgesToRemove = false(Nedges,1);
    for ith_deadEnd = 1:length(deadEnds)
        thisNode = deadEnds(ith_deadEnd);
        previousEdge = 0;
        while true
            % The kept edge of this node that the walk did not come along
            nextEdges = edgesOfNode{thisNode};
            nextEdges = nextEdges(keptEdges(nextEdges) & nextEdges~=previousEdge);
            if isempty(nextEdges) || edgesToRemove(nextEdges(1))
                break % already walked from the other end
            end
            thisEdge = nextEdges(1);
            edgesToRemove(thisEdge) = true;

            % Step to the other end of the edge; go on only through a node
            % with exactly two kept edges (the middle of a branch)
            otherNode = edgeNodes(thisEdge, edgeNodes(thisEdge,:)~=thisNode);
            if 2~=nodeDegree(otherNode)
                break
            end
            thisNode = otherNode;
            previousEdge = thisEdge;
        end
    end
    keptEdges(edgesToRemove) = false;
    ith_level = ith_level + 1;
end
end % Ends fcn_INTERNAL_pruneBranches

%% fcn_INTERNAL_distanceToOutline
function distances = fcn_INTERNAL_distanceToOutline(points, vertexSkeleton)
% The distance from each point to the nearest wall of the original shape
% (the edges of every piece at the first depth, holes included)
distances = inf(size(points,1),1);
for ith_polytope = 1:length(vertexSkeleton(1).polytope)
    thisPolytope = vertexSkeleton(1).polytope(ith_polytope);
    for ith_wall = 1:size(thisPolytope.Faces,1)
        wallStart  = thisPolytope.Vertices(thisPolytope.Faces(ith_wall,1),:);
        wallVector = thisPolytope.Vertices(thisPolytope.Faces(ith_wall,2),:) - wallStart;
        % How far along the wall (0 to 1) its nearest point is
        shareAlong = max(0, min(1, ((points - wallStart)*wallVector')/max(sum(wallVector.^2), realmin)));
        distances = min(distances, sum((points - wallStart - shareAlong*wallVector).^2,2).^0.5);
    end
end
end % Ends fcn_INTERNAL_distanceToOutline

%% fcn_INTERNAL_edgeLines
function [lineX, lineY] = fcn_INTERNAL_edgeLines(nodes, edgeNodes)
% The x and y data to draw many edges with one plot call: each edge is its
% two ends followed by NaN, which breaks the line. With no edges, one NaN
% point is returned, so the plot call still gives a line (for the legend).
Nedges = size(edgeNodes,1);
if 0==Nedges
    lineX = NaN;
    lineY = NaN;
    return
end
lineX = [nodes(edgeNodes(:,1),1) nodes(edgeNodes(:,2),1) nan(Nedges,1)]';
lineY = [nodes(edgeNodes(:,1),2) nodes(edgeNodes(:,2),2) nan(Nedges,1)]';
lineX = lineX(:);
lineY = lineY(:);
end % Ends fcn_INTERNAL_edgeLines

%% fcn_INTERNAL_outlineLines
function [lineX, lineY] = fcn_INTERNAL_outlineLines(vertexSkeleton)
% The x and y data to draw the outline of the shape (the edges of every
% piece at the first depth, holes included) with one plot call
lineX = zeros(0,1);
lineY = zeros(0,1);
for ith_polytope = 1:length(vertexSkeleton(1).polytope)
    thisPolytope = vertexSkeleton(1).polytope(ith_polytope);
    [pieceX, pieceY] = fcn_INTERNAL_edgeLines(thisPolytope.Vertices, thisPolytope.Faces);
    lineX = [lineX; pieceX]; %#ok<AGROW>
    lineY = [lineY; pieceY]; %#ok<AGROW>
end
end % Ends fcn_INTERNAL_outlineLines
