function [cut_distance, vertexSkeleton, skeletonInfo] = fcn_VSkel_polytopeFindWeightedSkeleton(vertices, options)
% fcn_VSkel_polytopeFindWeightedSkeleton
% Finds the WEIGHTED vertex skeleton of a 2D polygon: the paths its
% vertices follow when each wall (edge) moves inward at its own speed, its
% weight. A wall with a larger weight moves in faster, so the shrunk shape,
% and its middle line, keep further away from it (for example, a wall that
% is dangerous for a robot). With all weights 1, this is the ordinary
% vertex skeleton, as found by fcn_VSkel_polytopeFindVertexSkeleton.
%
% How it works: at "time" t, wall i has moved inward by Weights(i)*t, so
% it lies on the line
%        n_i . x = n_i . p_i + Weights(i)*t
% where n_i is the wall's inward unit normal and p_i one of its points.
% Every step is linear, so the code moves from one event to the next:
%   - an EDGE EVENT: a wall shrinks to length 0 (three walls meet at a
%     point); it is removed and its two neighbours are joined;
%   - a SPLIT EVENT: an inward-pointing (reflex) corner reaches another
%     wall of its loop; the loop is split in two at that point;
%   - a JOIN EVENT (shapes with holes): such a corner reaches a wall of
%     ANOTHER loop, for example a hole's corner reaching the outline; the
%     two loops become one loop there.
% A hole is a loop of its own that runs clockwise, so that the inside of
% the shape is on its left, as for the outline. The same steps then move
% it: a hole growing into the shape is the hole's own outline growing. The
% join cannot be skipped (each loop moved alone, then overlaid): past the
% first contact, a sharp corner would go on through the wall it reached and
% cut into the shape on the other side
% (Documentation_VertexSkeleton_weightedLimits.md, section 6).
% A corner between walls a and b moves with the velocity d that solves
%        [n_a; n_b] d = [Weights(a); Weights(b)]
% When a loop is squeezed down to two walls lying on top of each other, it
% becomes a line segment; its two ends move toward each other along it,
% each at the weight (speed) of the wall that capped that end, until they
% meet at a point. (The library's unweighted skeleton does the same with
% speed 1, so with all weights 1 the two agree.) Where two walls meet
% head-on along only PART of a loop, that part becomes a line segment in
% the same way, and the rest of the loop goes on. How a segment's ends move
% is a rule chosen here, not one proven by any source.
%
% FORMAT:
%
%       [cut_distance, vertexSkeleton, skeletonInfo] = fcn_VSkel_polytopeFindWeightedSkeleton(vertices, ...
%           (Weights=weights), (ParallelWeightRule=rule), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      input, in any order. Any option not given takes its default.
%
% INPUTS:
%
%      vertices: one closed loop, an (N+1)-by-2 matrix of xy points, the
%      first row repeated at the end, counter-clockwise. (A 1x1 cell array
%      holding such a loop is also accepted, as fcn_VSkel_loadTestShape
%      gives.) For a shape WITH HOLES, a cell array of such loops, as
%      fcn_VSkel_polytopeFindVertexSkeleton takes them; see below. Edge i runs from row i to row i+1. Before the skeleton is
%      found, repeated points (an edge of length 0) are dropped, and a
%      point in the middle of a straight wall is removed if the two parts
%      of the wall have the same weight; a loop given clockwise is turned
%      counter-clockwise (its weights follow their edges), with a warning
%      (identifier 'VSkel:loopClockwise').
%
%         Several loops: outer loops run counter-clockwise and holes
%         clockwise, in any order. They are cleaned by the library's rules
%         (fcn_VSkel_polytopeCleanLoops): a counter-clockwise loop inside
%         an outer loop is an error ('VSkel:holeWrongDirection'); a hole
%         that is not wholly inside is cut away, with the warning
%         'VSkel:holeNotInside'; a loop that crosses itself is cleaned up,
%         with the warning 'VSkel:loopSelfIntersects'. Each weight stays
%         with its edge, also for an edge that the clean-up shortens. An
%         edge the clean-up makes from two given edges of different
%         weights gets its weight from ParallelWeightRule.
%         For example, a 10 x 10 square with a 4 x 4 hole:
%            vertices = {[0 0; 10 0; 10 10; 0 10; 0 0], [3 3; 3 7; 7 7; 7 3; 3 3]};
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      Weights: one positive number per edge (N of them), the speed at
%      which that edge moves inward. Default is all 1. For a shape with
%      holes, a cell array with one such list per loop, in the order of the
%      loops in vertices, for example Weights={[1 1 1 1], [3 3 3 3]}. (One
%      list for several loops is an error, so that no weight can land on
%      the wrong loop.)
%
%      ParallelWeightRule: what to do when two walls of DIFFERENT weights,
%      facing the same way, lie on one straight line: in the input, or
%      brought together during the run when the wall between them
%      vanishes. The weighted skeleton is not uniquely defined there
%      (Biedl et al. 2015, section 4.1), so the two are merged into one
%      wall whose weight follows this rule:
%         'average' (default): the mean of the two weights (the merged
%            wall inherits from both, VertexSkeleton W017);
%         'max': the larger weight (the faster wall wins: the shape never
%            comes closer to the heavier wall than its weight asks);
%         'min': the smaller weight.
%      A warning ('VSkel:weightedParallelMerged') names the walls the first
%      time this happens in a run; skeletonInfo lists every merge.
%
%      FigNum: a figure number to plot the skeleton in (walls with a
%      weight other than 1 are drawn in red, with their weight). If set
%      to -1, skips any input checking or debugging, makes no plot, and
%      runs as fast as it can. Default is [] (no plot).
%
% OUTPUTS:
%
%      cut_distance: an M-by-1 array of the times t at which the skeleton
%      changes, from 0 to the time the last piece becomes a point. (With
%      all weights 1, the time is the cut distance.)
%
%      vertexSkeleton: the skeleton in the library's form, one entry per
%      time in cut_distance, so that fcn_VSkel_plotVertexSkeleton and
%      fcn_VSkel_animateVertexSkeleton draw it unchanged. Each piece
%      (separate region) at that time is
%         vertexSkeleton(depth).polytope(k)
%      with the fields
%         Vertices: V-by-2, one row per vertex (first vertex NOT repeated)
%         Faces: E-by-2, one row per edge, [start end], inside on the left
%            (a piece with holes has its outer loop's edges first, then
%            those of its holes, which run clockwise);
%            a line segment from a to b has Vertices [a; b] and Faces
%            [1 2; 2 1]; a point has one vertex and Faces zeros(0,2)
%         vector_direction_of_unit_cut: V-by-2, how far, and in which
%            direction, each vertex moves per unit of time, so that at a
%            time t up to the next entry of cut_distance the vertices are at
%               Vertices + vector_direction_of_unit_cut*(t - cut_distance(depth))
%         wallIndex: E-by-1, one entry per row of Faces: the number of the
%            input edge (wall) that face lies on, counted as in the input
%            (edge i runs from row i to row i+1 of vertices, also when the
%            loop was given clockwise). Weights(wallIndex) is the weight of
%            each face, except of a wall merged from two: wallWeight has it
%            for every face. With several loops, the edges are counted
%            on from loop to loop, in the order of the cell array given:
%            loop 1's N1 edges are 1 to N1, loop 2's are N1+1 to N1+N2, and
%            so on. So with
%               allWeights = [Weights{1}(:); Weights{2}(:); ...]
%            allWeights(wallIndex) is the weight given to that edge. After a join
%            or a split, one edge can be on several faces. A line segment's two faces each give the
%            wall they lie on: face [1 2] the wall pointing from vertex 1 to
%            vertex 2, face [2 1] the wall facing it from the other side.
%            Where the input had a point in the middle of a straight wall
%            (two edges of the same weight), the two edges are one wall,
%            and wallIndex gives the first of them. A point has
%            zeros(0,1).
%         wallWeight: E-by-1, one entry per row of Faces: the weight of the
%            wall that face lies on, at this depth: the speed the face moves
%            in at (for a line segment, whose line no longer moves, the speed
%            its two walls had). For a wall merged from two, it is the merged
%            weight. A point has zeros(0,1). fcn_VSkel_animateVertexSkeleton
%            uses this field to colour the walls by weight.
%      As in the library, a piece that has become a point is listed once,
%      at the time it became a point, and not after. Where a split leaves
%      two walls on one straight line (the same weight), the vertex
%      between them is kept and moves straight in, as the library does.
%      A wall merged from two (see ParallelWeightRule) gives the first of
%      the two input edges as its wallIndex, and the merged weight as its
%      wallWeight (the merges are listed in skeletonInfo.Merges).
%
%      skeletonInfo: says whether the run stayed where the weighted
%      skeleton is known to work (Documentation_VertexSkeleton_
%      weightedLimits.md, section 4), so a caller can check it:
%         Zone: 'works' (every step in the known-to-work zone) or
%            'uncertain' (the run passed through at least one of the cases
%            below, which are defined here but not confirmed by any
%            source). The first time a run meets each kind of case, a
%            warning says so.
%         Reasons: a string array, one line per kind of case met
%         Merges: K-by-4, one row per merge of two parallel walls of
%            different weights: [time, edgeA, edgeB, mergedWeight]
%            (warning 'VSkel:weightedParallelMerged')
%         NearlyParallel: K-by-4, one row per pair of adjacent walls of
%            different weights meeting at under 1 degree, facing nearly
%            the same way: [edgeA, edgeB, angleDegrees, cornerSpeed]. The
%            corner between them moves very fast, so its place is less
%            accurate (warning 'VSkel:weightedNearlyParallel')
%         UnequalSqueezes: K-by-3, one row per line segment left where two
%            walls of different weights met head-on: [time, edgeA, edgeB]
%            (warning 'VSkel:weightedUnequalSqueeze')
%      Edges are numbered as in the input (edge i runs from row i to row
%      i+1 of vertices; with several loops, as for wallIndex). Holes alone
%      do not make a run uncertain: the weighted skeleton of a shape with
%      holes is well defined for weights above 0 (Biedl et al. 2015).
%
%      FAR FROM THE ORIGIN the result can be wrong, with one loop too: the
%      corners of a shape with map coordinates are rounded, so walls meant
%      to be parallel, and events meant to be at one time, no longer are.
%      Measured (2026-12-26): right in all 816 runs up to 10000 times the
%      shape's size from the origin, wrong in about 3 of 100 at 100000
%      times, and in more than half at 1000000 times. Work out the corners
%      near the origin instead. With several loops, a warning
%      ('VSkel:weightedFarFromOrigin') says so past 20000 times. In such a
%      run, or once a part of a loop has been closed up, the function also
%      checks that no event changes the area, and stops with the error
%      'VSkel:weightedAreaChanged' if one does; this finds many wrong
%      results, not all.
%
% DEPENDENCIES:
%
%      fcn_VSkel_checkInput
%      fcn_VSkel_polytopeCleanLoops (only for several loops)
%      fcn_VSkel_plotVertexSkeleton (only for the plot)
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_VSkel_polytopeFindWeightedSkeleton for a full test
%       suite.
%
% This function was written on 2026_12_13 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - wrote the code, from the convex prototype of VertexSkeleton W015
%   % (Sean, D023): an event-driven algorithm with edge events and split
%   % events, so that non-convex shapes work too
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - each piece now also has the field wallIndex: the input edge each face
%   % lies on, so that fcn_VSkel_animateVertexSkeleton can colour the
%   % walls and the skeleton by weight (VertexSkeleton W018)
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
% - gating of the known-to-work zone (VertexSkeleton W017, design
%   % Documentation_VertexSkeleton_weightedLimits.md section 5; Q092,
%   % Q094, Q120 A, D050):
%   % * two walls of different weights on one straight line are merged
%   %   % into one wall (new option ParallelWeightRule: 'average', the
%   %   % default, 'max' or 'min'), no longer an error
%   %   % ('VSkel:weightedParallelWalls' is gone)
%   % * new third output skeletonInfo: Zone ('works' or 'uncertain'),
%   %   % Reasons, Merges, NearlyParallel, UnequalSqueezes, with a warning
%   %   % the first time a run meets each kind of uncertain case
%   % * adjacent walls of different weights at under 1 degree, facing
%   %   % nearly the same way, are warned about
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - inputs checked by fcn_VSkel_checkInput, not DebugTools; the library
%   % needs no other repo (VertexSkeleton W041, D053)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - shapes with holes (VertexSkeleton W042, design
%   % Documentation_VertexSkeleton_weightedLimits.md section 6):
%   % * each hole is a loop of its own, moved by the same code; a new join
%   %   % event makes two loops one where a corner of one reaches a wall of
%   %   % the other. The error 'VSkel:weightedHoles' is gone
%   % * Weights as a cell array, one list per loop; wallIndex counts the
%   %   % edges on from loop to loop; pieces with holes come out as the
%   %   % library gives them
% - two walls meeting head-on along only part of a loop leave a line
%   % segment there and the rest goes on, no longer an error. (Usually a
%   % split event has already cut that part off; it is needed when rounding
%   % sets events apart that belong together, far from the origin.) A check
%   % that no event changes the area stops many runs that rounding has
%   % spoiled ('VSkel:weightedAreaChanged')
% - for one loop, all other results are unchanged
% - for shapes with holes, every join and split of one moment is done
%   % together, from the walls (new fcn_INTERNAL_joinAndSplit): rooms with
%   % several pillars that met at one point stopped with
%   % VSkel:weightedNoEvent (VertexSkeleton B044)
% - one loop very far from the origin is warned about too
%   % (VSkel:weightedFarFromOrigin), and its area is checked at every event;
%   % before, it could be wrong with no message (VertexSkeleton B042)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - each piece now also has the field wallWeight: the weight each face moves
%   % at, which for a merged wall is the merged one; the other fields are
%   % unchanged (VertexSkeleton W071)

% TO-DO:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu
% - far from the origin (past about 10000 times the shape's size) results
%   % can be wrong: the corners are rounded when they are stored. It warns
% - how the ends of a line segment left by walls of different weights move
%   % is a chosen rule (each end at its capping wall's weight), confirmed by
%   % no source; such runs are marked uncertain
% - with unequal weights, non-convex skeletons can have cycles and
%   % crossings (Biedl et al. 2015); not studied yet
% - Not run by any test (coverage 2026-12-15, W014): lines 241-243, 409, 470 (debug printing), 397 and 438 (safety errors that should not happen), 786-788, 861, 874, 882-886, 900-901, 937 (rare events no test shape reaches yet); left as they are


% Declare the inputs. This block only names the inputs and sets the
% option defaults: it has no class, size, or validator checks, so it
% adds little time to each call. The real input checks are in the
% gated section below, which can be skipped with FigNum=-1 or with
% the MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS environment variable.
arguments
    vertices
    options.Weights = []   % One positive speed per edge (several loops: a cell array, one list per loop); [] for all 1
    options.ParallelWeightRule = 'average' % Weight of two merged parallel walls: 'average', 'max' or 'min'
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

% A 1x1 cell array holding one loop is accepted (fcn_VSkel_loadTestShape
% gives loops that way); more loops are a shape with holes, or several
% separate shapes
if iscell(vertices)
    if isempty(vertices)
        error('The vertices input is an empty cell array: give at least one closed loop.');
    end
    if isscalar(vertices)
        vertices = vertices{1};
        if iscell(options.Weights) && isscalar(options.Weights)
            options.Weights = options.Weights{1};
        end
    end
end
flagSeveralLoops = iscell(vertices);

if 0==flag_max_speed
    if flag_check_inputs
        % The number of inputs and the option names are checked by the
        % arguments block above

        if flagSeveralLoops
            % Check each loop, and its list of weights
            for ith_loop = 1:numel(vertices)
                fcn_VSkel_checkInput(vertices{ith_loop}, '2column_of_numbers',[3 4]);
            end
            fcn_INTERNAL_checkWeightsOfLoops(options.Weights, vertices);
        else
            % Check the vertices input: at least 3 points (4 rows, closed)
            fcn_VSkel_checkInput(vertices, '2column_of_numbers',[3 4]);
        end

        % Check the Weights option of one loop: one positive number per edge
        if ~flagSeveralLoops && ~isempty(options.Weights)
            Nedges = fcn_INTERNAL_countEdges(vertices);
            if ~isnumeric(options.Weights) || ~isvector(options.Weights) || numel(options.Weights)~=Nedges ...
                    || any(~isfinite(options.Weights)) || any(options.Weights<=0)
                error('The Weights option must be %.0f positive numbers, one per edge (edge i runs from row i to row i+1).',Nedges);
            end
        end

        % Check the ParallelWeightRule option: one of three words
        if ~(ischar(options.ParallelWeightRule) || isstring(options.ParallelWeightRule)) ...
                || ~any(strcmpi(options.ParallelWeightRule, {'average','max','min'}))
            error('The ParallelWeightRule option must be ''average'', ''max'' or ''min''.');
        end
    end
end
parallelWeightRule = lower(char(options.ParallelWeightRule));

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

% The weights, one per edge (all 1 if not given). With several loops, the
% lists are put one after the other, in the order of the loops
if flagSeveralLoops
    allPoints = vertcat(vertices{:});
    Nedges = sum(cellfun(@fcn_INTERNAL_countEdges, vertices));
else
    allPoints = vertices;
    Nedges = fcn_INTERNAL_countEdges(vertices);
end
if isempty(options.Weights)
    weights = ones(Nedges,1);
elseif flagSeveralLoops
    weightColumns = cellfun(@(oneList) oneList(:), options.Weights(:), 'UniformOutput', false);
    weights = vertcat(weightColumns{:});
else
    weights = options.Weights(:);
end

% Tolerances, scaled by the size of the shape (as the library does since
% D021): two events closer in time than timeTolerance are one event, and a
% length below lengthTolerance is zero
shapeSize       = max(max(allPoints,[],1) - min(allPoints,[],1));
flagFarFromOrigin = max(abs(allPoints(:))) > 20000*shapeSize;
if flagFarFromOrigin
    warning('on','backtrace');
    warning('VSkel:weightedFarFromOrigin',['The shape is %.0f times its own size from the origin. Its corners are then rounded so much that walls meant to be parallel may not be, ' ...
        'and the skeleton can be wrong. Give the corners measured from a point near the shape.'], max(abs(allPoints(:)))/shapeSize);
end
timeTolerance   = 1E-10*shapeSize/max(weights);
lengthTolerance = 1E-9*shapeSize;
tolerances.time   = timeTolerance;
tolerances.length = lengthTolerance;
tolerances.angle  = 1E-10;                 % sine of the angle below which two walls are parallel
tolerances.speed  = 1E-9*max(weights);     % a speed below this is zero

% EDIT HERE: the angle (degrees) under which two adjacent walls of
% different weights, facing nearly the same way, are warned about (Q092 A)
nearlyParallelDegrees = 1;

% What the run met outside the known-to-work zone (design section 4):
% filled as the run goes, and warned about the first time each kind is met
skeletonInfo.Zone            = 'works';
skeletonInfo.Reasons         = strings(0,1);
skeletonInfo.Merges          = zeros(0,4);  % [time edgeA edgeB mergedWeight]
skeletonInfo.NearlyParallel  = zeros(0,4);  % [edgeA edgeB angleDegrees cornerSpeed]
skeletonInfo.UnequalSqueezes = zeros(0,3);  % [time edgeA edgeB]

% Tidy the loops: open (no repeated last row), counter-clockwise (holes
% clockwise), no repeated points, no points in the middle of a straight
% wall (two walls on one line with different weights are merged by the
% rule). startLoops has one entry per loop
if flagSeveralLoops
    [startLoops, inputMerges] = fcn_INTERNAL_cleanSeveralLoops(vertices, weights, tolerances, parallelWeightRule);
else
    [startLoops, inputMerges] = fcn_INTERNAL_cleanInput(vertices, weights, tolerances, parallelWeightRule);
end
skeletonInfo = fcn_INTERNAL_noteMerges(skeletonInfo, inputMerges, parallelWeightRule);

% The walls: inward unit normal, offset, and weight. Wall i at time t is
% the line  walls.normals(i,:)*x = walls.offsets(i) + walls.weights(i)*t
% The walls of all loops are in one list, loop after loop
wallStarts = vertcat(startLoops.Points);
wallEnds   = zeros(0,2);
for ith_loop = 1:numel(startLoops)
    wallEnds = [wallEnds; startLoops(ith_loop).Points([2:end 1],:)]; %#ok<AGROW>
end
Nwalls = size(wallStarts,1);
edgeVectors = wallEnds - wallStarts;
edgeLengths = sqrt(sum(edgeVectors.^2,2));
walls.directions = edgeVectors./edgeLengths;                              % unit vector along each wall
walls.normals    = [-walls.directions(:,2) walls.directions(:,1)];        % inward (left) normal
walls.offsets    = sum(walls.normals.*wallStarts,2);
walls.weights    = vertcat(startLoops.Weights);
walls.inputEdges = vertcat(startLoops.InputEdges);                        % the input edge each wall came from

% The loops at the start: wall j of a loop runs from its vertex j to its
% vertex j+1; every vertex is a corner between two walls that are not
% parallel
loops = repmat(fcn_INTERNAL_emptyLoop, 1, numel(startLoops));
NwallsBefore = 0;
for ith_loop = 1:numel(startLoops)
    NwallsHere = size(startLoops(ith_loop).Points,1);
    loops(ith_loop).walls  = NwallsBefore + (1:NwallsHere)';
    loops(ith_loop).kind   = ones(NwallsHere,1);
    loops(ith_loop).cap    = zeros(NwallsHere,1);
    loops(ith_loop).pos    = zeros(NwallsHere,2);
    loops(ith_loop).vel    = zeros(NwallsHere,2);
    loops(ith_loop).region = startLoops(ith_loop).Region;
    for ith_vertex = 1:NwallsHere
        previousWall = NwallsBefore + mod(ith_vertex-2,NwallsHere)+1;
        [loops(ith_loop).pos(ith_vertex,:), loops(ith_loop).vel(ith_vertex,:)] = ...
            fcn_INTERNAL_cornerPositionAndVelocity(walls, previousWall, NwallsBefore+ith_vertex, 0);
    end
    NwallsBefore = NwallsBefore + NwallsHere;
end
skeletonInfo = fcn_INTERNAL_noteNearlyParallel(skeletonInfo, loops, walls, nearlyParallelDegrees, tolerances);

% The first depth: the shape as given, at time 0
currentTime  = 0;
cut_distance = 0;
vertexSkeleton = struct('polytope',{});
vertexSkeleton(1).polytope = fcn_INTERNAL_piecesForOutput(loops, zeros(0,2), walls);

% Move from event to event until every piece has become a point
maxSteps = 50*Nwalls^2 + 100;
maxSameTimeEvents = 20*Nwalls + 100; % an event removes a wall or cuts or joins loops: far fewer are possible at one time
lastTraceTime = -inf;                % when loops were last joined and cut apart from their walls (several loops only)
flagCheckArea = flagSeveralLoops || flagFarFromOrigin; % check that no event changes the area? (also once a part of a loop has been closed up)
for ith_step = 1:maxSteps
    if isempty(loops)
        break
    end

    % The next event, over all loops
    nextEvent = fcn_INTERNAL_findNextEvent(loops, walls, currentTime, tolerances, flagSeveralLoops, lastTraceTime);
    if isinf(nextEvent.time)
        error('VSkel:weightedNoEvent','fcn_VSkel_polytopeFindWeightedSkeleton found no next event at time %.6g, but pieces are left. This should not happen: please report the shape.',currentTime);
    end

    % Move everything to that time
    loops = fcn_INTERNAL_moveLoops(loops, walls, nextEvent.time - currentTime, nextEvent.time);
    currentTime = nextEvent.time;
    areaBefore  = fcn_INTERNAL_totalArea(loops);

    % Apply this event, then every other event at the same time (within
    % timeTolerance), one after the other
    finishedPoints = zeros(0,2);
    NsameTimeEvents = 0;
    flagMoreNow = true;
    while flagMoreNow
        while flagMoreNow
            if flag_do_debug
                fprintf(1,'   t = %.10g: event type %d in loop %d\n',currentTime,nextEvent.type,nextEvent.loop);
            end
            NsameTimeEvents = NsameTimeEvents + 1;
            if NsameTimeEvents > maxSameTimeEvents
                error('VSkel:weightedTooManySteps','fcn_VSkel_polytopeFindWeightedSkeleton found more than %.0f events at time %.6g. Please report the shape.',maxSameTimeEvents,currentTime);
            end
            if flagSeveralLoops && any(nextEvent.type==[2 4])
                % Corners land on walls: every join and split of this moment
                % is done together (VertexSkeleton B044)
                [loops, newPoints, walls, eventMerges, eventSqueezes] = ...
                    fcn_INTERNAL_joinAndSplit(loops, walls, currentTime, tolerances, parallelWeightRule);
                skeletonInfo = fcn_INTERNAL_noteUnequalSqueezes(skeletonInfo, eventSqueezes, currentTime, walls);
                lastTraceTime = currentTime;
            else
                [loops, newPoints, walls, eventMerges] = fcn_INTERNAL_applyEvent(loops, walls, nextEvent, currentTime, tolerances, parallelWeightRule);
            end
            finishedPoints = [finishedPoints; newPoints]; %#ok<AGROW>
            skeletonInfo = fcn_INTERNAL_noteMerges(skeletonInfo, eventMerges, parallelWeightRule);

            [nextEvent, flagMoreNow] = fcn_INTERNAL_nextEventNow(loops, walls, currentTime, tolerances, flagSeveralLoops, lastTraceTime);
            if flagMoreNow && nextEvent.time > currentTime
                loops = fcn_INTERNAL_moveLoops(loops, walls, nextEvent.time - currentTime, nextEvent.time);
                currentTime = nextEvent.time;
            end
        end

        % Loops, and parts of loops, squeezed to zero width become line
        % segments (or points)
        [loops, newPoints, unequalSqueezes, walls, squeezeMerges, flagPartSqueezed] = ...
            fcn_INTERNAL_finishSqueezedLoops(loops, walls, tolerances, currentTime, parallelWeightRule);
        finishedPoints = [finishedPoints; newPoints]; %#ok<AGROW>
        skeletonInfo = fcn_INTERNAL_noteUnequalSqueezes(skeletonInfo, unequalSqueezes, currentTime, walls);
        skeletonInfo = fcn_INTERNAL_noteMerges(skeletonInfo, squeezeMerges, parallelWeightRule);

        % Taking away a squeezed part makes a new corner, which may bring
        % another event at this same time
        if flagPartSqueezed
            flagCheckArea = true;
            [nextEvent, flagMoreNow] = fcn_INTERNAL_nextEventNow(loops, walls, currentTime, tolerances, flagSeveralLoops, lastTraceTime);
        end
    end

    % An event joins, cuts or drops only parts of zero width, so it does
    % not change the area. If it did, events that belong together were
    % taken apart by rounding: better an error than a wrong skeleton
    areaChange = fcn_INTERNAL_totalArea(loops) - areaBefore;
    if flagCheckArea && abs(areaChange) > 1E-6*shapeSize^2
        error('VSkel:weightedAreaChanged',['At time %.6g, the events changed the area by %.3g, which no event can do, so the skeleton would be wrong from there on. ' ...
            'Rounding does this to a shape far from the origin (more than about 10000 times its own size): give its corners measured from a point near the shape. If it is near the origin already, please report the shape.'],currentTime,areaChange);
    end

    % New corners made by this step's events: any nearly parallel pair?
    skeletonInfo = fcn_INTERNAL_noteNearlyParallel(skeletonInfo, loops, walls, nearlyParallelDegrees, tolerances);

    % Record this depth
    cut_distance(end+1,1) = currentTime; %#ok<AGROW>
    vertexSkeleton(end+1).polytope = fcn_INTERNAL_piecesForOutput(loops, finishedPoints, walls); %#ok<AGROW>
end
if ~isempty(loops)
    error('VSkel:weightedTooManySteps','fcn_VSkel_polytopeFindWeightedSkeleton did not finish within %.0f steps. Please report the shape.',maxSteps);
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
    figHandle = fcn_VSkel_plotVertexSkeleton(cut_distance, vertexSkeleton, FigNum=figNum);
    axesHandle = findobj(figHandle,'Type','axes');
    axesHandle = axesHandle(1);
    hold(axesHandle,'on');

    % The walls with a weight other than 1: thick red, with their weight
    for ith_wall = 1:Nwalls
        if abs(walls.weights(ith_wall)-1) > 1E-12
            thisWallEnds = [wallStarts(ith_wall,:); wallEnds(ith_wall,:)];
            plot(axesHandle, thisWallEnds(:,1), thisWallEnds(:,2), 'r-', 'LineWidth', 4);
            text(axesHandle, mean(thisWallEnds(:,1)), mean(thisWallEnds(:,2)), sprintf('  w = %g',walls.weights(ith_wall)), 'Color','r');
        end
    end
    title(axesHandle, 'Weighted vertex skeleton', 'FontWeight','normal');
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
%  |_|  |_|\__,_|_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% fcn_INTERNAL_countEdges
function Nedges = fcn_INTERNAL_countEdges(vertices)
% The number of edges of a loop: the number of rows, less one if the first
% row is repeated at the end
Nedges = size(vertices,1);
if Nedges>1 && isequal(vertices(1,:),vertices(end,:))
    Nedges = Nedges - 1;
end
end % Ends fcn_INTERNAL_countEdges

%% fcn_INTERNAL_checkWeightsOfLoops
function fcn_INTERNAL_checkWeightsOfLoops(weightLists, inputLoops)
% The Weights option of a shape with several loops: empty (all 1), or a
% cell array with, for each loop, one positive number per edge
if isempty(weightLists)
    return
end
Nloops = numel(inputLoops);
if ~iscell(weightLists) || numel(weightLists)~=Nloops
    error('VSkel:weightedBadWeights','For a shape with %.0f loops, the Weights option must be a cell array with %.0f lists, one per loop in the same order, for example Weights={outlineWeights, holeWeights}.',Nloops,Nloops);
end
for ith_loop = 1:Nloops
    thisList = weightLists{ith_loop};
    Nedges = fcn_INTERNAL_countEdges(inputLoops{ith_loop});
    if ~isnumeric(thisList) || ~isvector(thisList) || numel(thisList)~=Nedges || any(~isfinite(thisList)) || any(thisList<=0)
        error('VSkel:weightedBadWeights','Weights{%.0f} must be %.0f positive numbers, one per edge of loop %.0f (edge i runs from row i to row i+1).',ith_loop,Nedges,ith_loop);
    end
end
end % Ends fcn_INTERNAL_checkWeightsOfLoops

%% fcn_INTERNAL_cleanSeveralLoops
function [startLoops, merges] = fcn_INTERNAL_cleanSeveralLoops(inputLoops, weights, tolerances, parallelWeightRule)
% Cleans the loops of a shape with holes by the library's rules
% (fcn_VSkel_polytopeCleanLoops) and gives each edge that is left the
% weight and the number of the input edge it lies on. The input edges are
% numbered on from loop to loop, and weights lists them in that order.
% startLoops has one entry per loop: Points (open, inside of the shape on
% the left), Weights, InputEdges, and Region, the number of the separate
% region (an outer loop with its holes) the loop belongs to. merges is as
% in fcn_INTERNAL_cleanInput.
closedLoops = cell(numel(inputLoops),1);
edgeStarts = zeros(0,2);
edgeEnds   = zeros(0,2);
for ith_loop = 1:numel(inputLoops)
    openLoop = inputLoops{ith_loop}(1:fcn_INTERNAL_countEdges(inputLoops{ith_loop}),:);
    closedLoops{ith_loop} = [openLoop; openLoop(1,:)];
    edgeStarts = [edgeStarts; openLoop]; %#ok<AGROW>
    edgeEnds   = [edgeEnds; openLoop([2:end 1],:)]; %#ok<AGROW>
end
[cleanLoops, loopInfo] = fcn_VSkel_polytopeCleanLoops(closedLoops, FigNum=-1);
if isempty(cleanLoops)
    error('VSkel:weightedTooFewPoints','Nothing is left of the shape once its holes are cut away.');
end

merges = zeros(0,4);
startLoops = struct('Points',cell(1,numel(cleanLoops)),'Weights',[],'InputEdges',[],'Region',[]);
for ith_loop = 1:numel(cleanLoops)
    loopPoints  = cleanLoops{ith_loop}(1:end-1,:);
    Npoints     = size(loopPoints,1);
    loopWeights = zeros(Npoints,1);
    loopEdges   = zeros(Npoints,1);
    for ith_edge = 1:Npoints
        % The input edges under this edge, in order along it. There are
        % several where the clean-up made one straight wall of them; if
        % their weights differ, the rule gives the wall's weight (Q120 A)
        edgesUnder = fcn_INTERNAL_inputEdgesUnder(loopPoints(ith_edge,:), loopPoints(mod(ith_edge,Npoints)+1,:), edgeStarts, edgeEnds, tolerances);
        if isempty(edgesUnder)
            error('VSkel:weightedUnsupported','After the clean-up, the edge from (%.6g, %.6g) lies on no input edge, so its weight is not known. Please report the shape.',loopPoints(ith_edge,1),loopPoints(ith_edge,2));
        end
        loopEdges(ith_edge)   = edgesUnder(1);
        loopWeights(ith_edge) = weights(edgesUnder(1));
        for nextEdge = edgesUnder(2:end)'
            if abs(loopWeights(ith_edge)-weights(nextEdge)) > 1E-12*max(weights)
                loopWeights(ith_edge) = fcn_INTERNAL_mergedWeight(loopWeights(ith_edge), weights(nextEdge), parallelWeightRule);
                merges(end+1,:) = [0 loopEdges(ith_edge) nextEdge loopWeights(ith_edge)]; %#ok<AGROW>
            end
        end
    end
    [loopPoints, loopWeights, loopEdges, loopMerges] = fcn_INTERNAL_tidyLoop(loopPoints, loopWeights, loopEdges, tolerances, parallelWeightRule);
    merges = [merges; loopMerges]; %#ok<AGROW>
    startLoops(ith_loop).Points     = loopPoints;
    startLoops(ith_loop).Weights    = loopWeights;
    startLoops(ith_loop).InputEdges = loopEdges;
    startLoops(ith_loop).Region     = loopInfo.PieceOfLoop(ith_loop);
end
end % Ends fcn_INTERNAL_cleanSeveralLoops

%% fcn_INTERNAL_inputEdgesUnder
function edgesUnder = fcn_INTERNAL_inputEdgesUnder(startPoint, endPoint, edgeStarts, edgeEnds, tolerances)
% The input edges that lie along the edge from startPoint to endPoint:
% on the same line (to within the length tolerance), pointing the same way,
% and overlapping it. In order along the edge.
edgeLength = norm(endPoint - startPoint);
edgeDirection = (endPoint - startPoint)/edgeLength;
edgeNormal = [-edgeDirection(2) edgeDirection(1)];
alongStart = (edgeStarts - startPoint)*edgeDirection';
alongEnd   = (edgeEnds - startPoint)*edgeDirection';
overlap = min(alongEnd,edgeLength) - max(alongStart,0);

% On the same line: the shorter of the two edges has both its ends on the
% line of the longer one (the line of a very short edge is not accurate)
inputVectors = edgeEnds - edgeStarts;
inputLengths = max(sqrt(sum(inputVectors.^2,2)), realmin);
inputNormals = [-inputVectors(:,2) inputVectors(:,1)]./inputLengths;
offThisLine  = max(abs([(edgeStarts - startPoint)*edgeNormal' (edgeEnds - startPoint)*edgeNormal']),[],2);
offInputLine = max(abs([sum((startPoint - edgeStarts).*inputNormals,2) sum((endPoint - edgeStarts).*inputNormals,2)]),[],2);
flagShorter  = inputLengths < edgeLength;
offLine = offInputLine;
offLine(flagShorter) = offThisLine(flagShorter);

edgesUnder = find(offLine <= tolerances.length & alongEnd > alongStart & overlap > tolerances.length);
[~, sortOrder] = sort(alongStart(edgesUnder));
edgesUnder = edgesUnder(sortOrder);
end % Ends fcn_INTERNAL_inputEdgesUnder

%% fcn_INTERNAL_cleanInput
function [startLoop, merges] = fcn_INTERNAL_cleanInput(vertices, weights, tolerances, parallelWeightRule)
% For one loop: makes it open (no repeated last row) and counter-clockwise,
% and tidies it (fcn_INTERNAL_tidyLoop). Each weight stays with its edge:
% edge i runs from point i to point i+1. startLoop has the fields Points,
% Weights, InputEdges (for each edge kept, the input edge it came from) and
% Region (1).
loopPoints = vertices;
if size(loopPoints,1)>1 && isequal(loopPoints(1,:),loopPoints(end,:))
    loopPoints = loopPoints(1:end-1,:);
end
inputEdges = (1:size(loopPoints,1))';

% Counter-clockwise? The signed area is positive if so. Turning the loop
% around: [p1 p2 ... pN] becomes [p1 pN ... p2], and edge i (pi to pi+1)
% is then edge N+1-i, so the weights are flipped
signedArea = 0.5*sum(loopPoints(:,1).*loopPoints([2:end 1],2) - loopPoints([2:end 1],1).*loopPoints(:,2));
if signedArea<0
    warning('on','backtrace');
    warning('VSkel:loopClockwise','The loop was given clockwise; it is turned counter-clockwise, and its weights follow their edges.');
    loopPoints = [loopPoints(1,:); flipud(loopPoints(2:end,:))];
    weights = flipud(weights);
    inputEdges = flipud(inputEdges);
end
[loopPoints, weights, inputEdges, merges] = fcn_INTERNAL_tidyLoop(loopPoints, weights, inputEdges, tolerances, parallelWeightRule);
startLoop = struct('Points',loopPoints,'Weights',weights,'InputEdges',inputEdges,'Region',1);
end % Ends fcn_INTERNAL_cleanInput

%% fcn_INTERNAL_tidyLoop
function [loopPoints, weights, inputEdges, merges] = fcn_INTERNAL_tidyLoop(loopPoints, weights, inputEdges, tolerances, parallelWeightRule)
% Removes repeated points and points in the middle of a straight wall from
% an open loop. Two edges on one straight line with different weights are
% merged, their weight set by parallelWeightRule; merges lists each one as
% [0 edgeA edgeB mergedWeight] (input edge numbers).
merges = zeros(0,4);

% Remove repeated points and points on a straight wall, until none is left
flagChanged = true;
while flagChanged
    flagChanged = false;
    Npoints = size(loopPoints,1);
    if Npoints<3
        error('VSkel:weightedTooFewPoints','The loop has fewer than 3 distinct corners after repeated points and points on a straight wall are removed.');
    end
    edgeVectors = loopPoints([2:end 1],:) - loopPoints;
    edgeLengths = sqrt(sum(edgeVectors.^2,2));

    % A repeated point: edge i has length 0. Point i and weight i are
    % removed, so edge i-1 now runs to point i+1 with its own weight
    ith_short = find(edgeLengths<=tolerances.length,1);
    if ~isempty(ith_short)
        loopPoints(ith_short,:) = [];
        weights(ith_short) = [];
        inputEdges(ith_short) = [];
        flagChanged = true;
        continue
    end

    % A point in the middle of a straight wall: edges i-1 and i point the
    % same way. Point i is removed (edge i-1 then runs to point i+1). With
    % different weights the skeleton is not uniquely defined there, so the
    % one wall left takes the weight the rule gives (Q120 A)
    edgeDirections = edgeVectors./edgeLengths;
    previousDirections = edgeDirections([end 1:end-1],:);
    crossValues = previousDirections(:,1).*edgeDirections(:,2) - previousDirections(:,2).*edgeDirections(:,1);
    dotValues   = sum(previousDirections.*edgeDirections,2);
    ith_straight = find(abs(crossValues)<=tolerances.angle & dotValues>0,1);
    if ~isempty(ith_straight)
        previousEdge = mod(ith_straight-2,Npoints)+1;
        if abs(weights(previousEdge)-weights(ith_straight)) > 1E-12*max(weights)
            mergedWeight = fcn_INTERNAL_mergedWeight(weights(previousEdge), weights(ith_straight), parallelWeightRule);
            merges(end+1,:) = [0 inputEdges(previousEdge) inputEdges(ith_straight) mergedWeight]; %#ok<AGROW>
            weights(previousEdge) = mergedWeight;
        end
        loopPoints(ith_straight,:) = [];
        weights(ith_straight) = [];
        inputEdges(ith_straight) = [];
        flagChanged = true;
        continue
    end

    % A spike of zero width: edges i-1 and i point opposite ways
    ith_spike = find(abs(crossValues)<=tolerances.angle & dotValues<0,1);
    if ~isempty(ith_spike)
        error('VSkel:weightedUnsupported','The loop doubles back on itself at point %.0f (a spike of zero width); this is not supported.',ith_spike);
    end
end
end % Ends fcn_INTERNAL_tidyLoop

%% fcn_INTERNAL_emptyLoop
function thisLoop = fcn_INTERNAL_emptyLoop
% One loop of walls, in order (counter-clockwise; a hole clockwise). Wall j
% runs from vertex j to vertex j+1, so vertex j sits between wall j-1 and
% wall j.
%   walls: the wall numbers, in order
%   kind:  for each vertex, 1 = a corner (its two walls not parallel),
%          2 = a vertex on a straight line (two walls on one line, same
%          weight; it moves straight in), 3 = a vertex where two walls lie
%          on top of each other, facing opposite ways (the end of a part
%          squeezed to zero width). (Kind 4, two walls of different
%          weights on one line, exists only until fcn_INTERNAL_mergeWallsAt
%          merges them.)
%   cap:   for kind 3, the wall that capped that end (its weight sets the
%          speed of the end once the part is a line segment)
%   pos, vel: each vertex's position now and its velocity
%   isSegment: true once the loop is a line segment (two vertices whose
%          line no longer moves; its ends move along it)
%   region: the number of the separate region the loop bounds. An outer
%          loop and its holes share one number; only loops of one region
%          can meet. (0 for a line segment.)
thisLoop = struct('walls',zeros(0,1),'kind',zeros(0,1),'cap',zeros(0,1), ...
    'pos',zeros(0,2),'vel',zeros(0,2),'isSegment',false,'region',0);
end % Ends fcn_INTERNAL_emptyLoop

%% fcn_INTERNAL_cornerPositionAndVelocity
function [position, velocity] = fcn_INTERNAL_cornerPositionAndVelocity(walls, wallA, wallB, thisTime)
% The corner where walls A and B meet at time thisTime, and its velocity:
% the solutions of [nA; nB] x = [offsetA + wA*t; offsetB + wB*t] and
% [nA; nB] d = [wA; wB], written out for a 2x2 matrix
nA = walls.normals(wallA,:);
nB = walls.normals(wallB,:);
determinant = nA(1)*nB(2) - nA(2)*nB(1);
inverseTimesDeterminant = [nB(2) -nA(2); -nB(1) nA(1)];
velocity = (inverseTimesDeterminant*[walls.weights(wallA); walls.weights(wallB)])'/determinant;
position = (inverseTimesDeterminant*[walls.offsets(wallA) + walls.weights(wallA)*thisTime; ...
    walls.offsets(wallB) + walls.weights(wallB)*thisTime])'/determinant;
end % Ends fcn_INTERNAL_cornerPositionAndVelocity

%% fcn_INTERNAL_makeVertex
function [kind, position, velocity, capWall] = fcn_INTERNAL_makeVertex(walls, wallA, wallB, meetingPoint, capCandidate, thisTime, tolerances)
% A new vertex between walls A and B (A before B), made at meetingPoint
% at time thisTime by an event:
%   - walls not parallel: a corner, placed where the two lines cross;
%   - walls on one line, facing the same way, same weight: a vertex on a
%     straight line, moving straight in (the library keeps such vertices);
%     different weights: kind 4, "merge these two walls" (the skeleton is
%     not uniquely defined there; the caller merges them by the rule, in
%     fcn_INTERNAL_mergeWallsAt);
%   - walls on top of each other, facing opposite ways: the end of a part
%     squeezed to zero width; capCandidate is the wall that capped it.
directionA = walls.directions(wallA,:);
directionB = walls.directions(wallB,:);
crossValue = directionA(1)*directionB(2) - directionA(2)*directionB(1);
capWall = 0;
if abs(crossValue) > tolerances.angle
    kind = 1;
    [position, velocity] = fcn_INTERNAL_cornerPositionAndVelocity(walls, wallA, wallB, thisTime);
elseif sum(directionA.*directionB) > 0
    if abs(walls.weights(wallA)-walls.weights(wallB)) > 1E-12*max(walls.weights)
        kind = 4; % to be merged by the caller
        position = meetingPoint;
        velocity = [0 0];
        return
    end
    kind = 2;
    position = meetingPoint;
    velocity = walls.weights(wallA)*walls.normals(wallA,:);
else
    kind = 3;
    position = meetingPoint;
    capWall = capCandidate;
    % A velocity is needed only while the other events at this time are
    % applied (after them, such a loop becomes a line segment): use the
    % corner of wall A and the cap wall, if they are not parallel
    velocity = [0 0];
    if capWall>0
        directionCap = walls.directions(capWall,:);
        if abs(directionA(1)*directionCap(2) - directionA(2)*directionCap(1)) > tolerances.angle
            [~, velocity] = fcn_INTERNAL_cornerPositionAndVelocity(walls, wallA, capWall, thisTime);
        end
    end
end
end % Ends fcn_INTERNAL_makeVertex

%% fcn_INTERNAL_moveLoops
function loops = fcn_INTERNAL_moveLoops(loops, walls, timeStep, newTime)
% Moves every loop forward by timeStep, to newTime. Corners are placed
% exactly where their two walls cross at newTime; other vertices move by
% their velocity.
for ith_loop = 1:numel(loops)
    loops(ith_loop).pos = loops(ith_loop).pos + loops(ith_loop).vel*timeStep;
    if ~loops(ith_loop).isSegment
        Nvertices = numel(loops(ith_loop).walls);
        for ith_vertex = find(loops(ith_loop).kind==1)'
            previousWall = loops(ith_loop).walls(mod(ith_vertex-2,Nvertices)+1);
            thisWall     = loops(ith_loop).walls(ith_vertex);
            loops(ith_loop).pos(ith_vertex,:) = fcn_INTERNAL_cornerPositionAndVelocity(walls, previousWall, thisWall, newTime);
        end
    end
end
end % Ends fcn_INTERNAL_moveLoops

%% fcn_INTERNAL_nextEventNow
function [nextEvent, flagIsNow] = fcn_INTERNAL_nextEventNow(loops, walls, currentTime, tolerances, flagSeveralLoops, lastTraceTime)
% The next event, and whether it is at the present time (to within the
% time tolerance)
nextEvent = fcn_INTERNAL_findNextEvent(loops, walls, currentTime, tolerances, flagSeveralLoops, lastTraceTime);
flagIsNow = nextEvent.time <= currentTime + tolerances.time;
end % Ends fcn_INTERNAL_nextEventNow

%% fcn_INTERNAL_findNextEvent
function nextEvent = fcn_INTERNAL_findNextEvent(loops, walls, currentTime, tolerances, flagSeveralLoops, lastTraceTime)
% The next event over all loops. Type 1: an edge shrinks to length 0.
% Type 2: a reflex corner reaches another wall of its loop (a split).
% Type 3: the two ends of a line segment meet. Type 4: a reflex corner
% reaches a wall of another loop of its region (a join). Of events at the
% same time (within the time tolerance), edge and segment events come
% before splits and joins.
candidates = zeros(0,7);   % [time type loop j k where otherLoop], where: 0 inside, 1 at the wall's start, 2 at its end
for ith_loop = 1:numel(loops)
    thisLoop = loops(ith_loop);
    Nvertices = numel(thisLoop.walls);
    if thisLoop.isSegment
        % The ends meet when the gap between them closes
        alongDirection = walls.directions(thisLoop.walls(1),:);
        gapLength  = (thisLoop.pos(2,:) - thisLoop.pos(1,:))*alongDirection';
        gapClosing = -(thisLoop.vel(2,:) - thisLoop.vel(1,:))*alongDirection';
        if gapClosing > tolerances.speed
            candidates(end+1,:) = [currentTime + max(gapLength,0)/gapClosing, 3, ith_loop, 1, 0, 0, 0]; %#ok<AGROW>
        end
        continue
    end

    nextVertex = [2:Nvertices 1]';
    % Edge events: the length of wall j, from vertex j to vertex j+1,
    % changes at a steady rate
    for jth = 1:Nvertices
        alongDirection = walls.directions(thisLoop.walls(jth),:);
        lengthNow  = (thisLoop.pos(nextVertex(jth),:) - thisLoop.pos(jth,:))*alongDirection';
        lengthRate = (thisLoop.vel(nextVertex(jth),:) - thisLoop.vel(jth,:))*alongDirection';
        if lengthRate < -tolerances.speed
            candidates(end+1,:) = [currentTime + max(lengthNow,0)/(-lengthRate), 1, ith_loop, jth, 0, 0, 0]; %#ok<AGROW>
        elseif abs(lengthNow) <= tolerances.length
            % Length 0 now and not growing: it goes now
            candidates(end+1,:) = [currentTime, 1, ith_loop, jth, 0, 0, 0]; %#ok<AGROW>
        end
    end

    % Split events: a reflex corner j (between walls a and b) reaching
    % wall k of the same loop, within that wall's moving segment. Join
    % events: the same, with a wall of another loop of the same region
    otherLoops = zeros(1,0);
    if flagSeveralLoops
        otherLoops = find([loops.region]==thisLoop.region & ~[loops.isSegment]);
        otherLoops(otherLoops==ith_loop) = [];
    end
    if Nvertices<4 && isempty(otherLoops)
        continue
    end
    previousVertex = [Nvertices 1:Nvertices-1]';
    for jth = find(thisLoop.kind==1)'
        wallA = thisLoop.walls(previousVertex(jth));
        wallB = thisLoop.walls(jth);
        directionA = walls.directions(wallA,:);
        directionB = walls.directions(wallB,:);
        if directionA(1)*directionB(2) - directionA(2)*directionB(1) >= -tolerances.angle
            continue % not reflex
        end
        for otherLoop = otherLoops
            joinCandidates = fcn_INTERNAL_findJoins(thisLoop, jth, loops(otherLoop), walls, currentTime, tolerances);
            Njoins = size(joinCandidates,1);
            candidates = [candidates; joinCandidates(:,1) repmat([4 ith_loop jth],Njoins,1) joinCandidates(:,2:3) repmat(otherLoop,Njoins,1)]; %#ok<AGROW>
        end
        if Nvertices<4
            continue % a loop of three walls cannot be split
        end
        for kth = 1:Nvertices
            if kth==jth || kth==previousVertex(jth)
                continue % the corner's own walls
            end
            wallE = thisLoop.walls(kth);
            normalE = walls.normals(wallE,:);
            % Signed distance of the corner inside wall E's line, and its rate
            distanceNow  = normalE*thisLoop.pos(jth,:)' - (walls.offsets(wallE) + walls.weights(wallE)*currentTime);
            distanceRate = normalE*thisLoop.vel(jth,:)' - walls.weights(wallE);
            if distanceNow < -tolerances.length || distanceRate >= -tolerances.speed
                continue % behind the wall, or not moving toward it
            end
            hitTime = currentTime + max(distanceNow,0)/(-distanceRate);
            timeStep = hitTime - currentTime;
            hitPoint   = thisLoop.pos(jth,:) + thisLoop.vel(jth,:)*timeStep;
            wallStart  = thisLoop.pos(kth,:) + thisLoop.vel(kth,:)*timeStep;
            wallEnd    = thisLoop.pos(nextVertex(kth),:) + thisLoop.vel(nextVertex(kth),:)*timeStep;
            alongDirection = walls.directions(wallE,:);
            wallLength = (wallEnd - wallStart)*alongDirection';
            alongHit   = (hitPoint - wallStart)*alongDirection';
            if wallLength < -tolerances.length || alongHit < -tolerances.length || alongHit > wallLength + tolerances.length
                continue % the wall has gone, or the corner passes beside it
            end
            if abs(alongHit) <= tolerances.length
                whereOnWall = 1;
                if kth==nextVertex(jth)
                    continue % that is the corner's neighbour: an edge event
                end
            elseif abs(alongHit - wallLength) <= tolerances.length
                whereOnWall = 2;
                if nextVertex(kth)==previousVertex(jth)
                    continue % that is the corner's neighbour: an edge event
                end
            else
                whereOnWall = 0;
            end
            candidates(end+1,:) = [hitTime, 2, ith_loop, jth, kth, whereOnWall, 0]; %#ok<AGROW>
        end
    end
end

nextEvent = struct('time',inf,'type',0,'loop',0,'j',0,'k',0,'where',0,'other',0);
if isempty(candidates)
    return
end
% Contacts at the moment the loops were last traced are done already
flagIsContact = candidates(:,2)==2 | candidates(:,2)==4;
candidates(flagIsContact & candidates(:,1) <= lastTraceTime + tolerances.time,:) = [];
if isempty(candidates)
    return
end
earliestTime = min(candidates(:,1));
nearlyFirst = candidates(candidates(:,1) <= earliestTime + tolerances.time,:);
% Edge and segment events first, then splits and joins; then the earliest
flagIsSplit = nearlyFirst(:,2)==2 | nearlyFirst(:,2)==4;
[~, sortOrder] = sortrows([flagIsSplit nearlyFirst(:,1)]);
chosen = nearlyFirst(sortOrder(1),:);
nextEvent.time  = max(chosen(1), currentTime);
nextEvent.type  = chosen(2);
nextEvent.loop  = chosen(3);
nextEvent.j     = chosen(4);
nextEvent.k     = chosen(5);
nextEvent.where = chosen(6);
nextEvent.other = chosen(7);
end % Ends fcn_INTERNAL_findNextEvent

%% fcn_INTERNAL_findJoins
function joins = fcn_INTERNAL_findJoins(thisLoop, jth, otherLoop, walls, currentTime, tolerances)
% When and where the reflex corner jth of thisLoop reaches a wall of
% otherLoop, each wall and corner moving on as it does now: rows
% [time k where], as in fcn_INTERNAL_findNextEvent
wallsE      = otherLoop.walls;
Nother      = numel(wallsE);
nextVertex  = [2:Nother 1]';
position    = thisLoop.pos(jth,:);
velocity    = thisLoop.vel(jth,:);
% Signed distance of the corner inside each wall's line, and its rate
distanceNow  = walls.normals(wallsE,:)*position' - (walls.offsets(wallsE) + walls.weights(wallsE)*currentTime);
distanceRate = walls.normals(wallsE,:)*velocity' - walls.weights(wallsE);
flagToward   = distanceNow >= -tolerances.length & distanceRate < -tolerances.speed;
timeStep     = zeros(Nother,1);
timeStep(flagToward) = max(distanceNow(flagToward),0)./(-distanceRate(flagToward));
hitPoints  = position + velocity.*timeStep;
wallStarts = otherLoop.pos + otherLoop.vel.*timeStep;
wallEnds   = otherLoop.pos(nextVertex,:) + otherLoop.vel(nextVertex,:).*timeStep;
wallLength = sum((wallEnds - wallStarts).*walls.directions(wallsE,:),2);
alongHit   = sum((hitPoints - wallStarts).*walls.directions(wallsE,:),2);
flagOnWall = wallLength >= -tolerances.length & alongHit >= -tolerances.length & alongHit <= wallLength + tolerances.length;
whereOnWall = zeros(Nother,1);
whereOnWall(abs(alongHit - wallLength) <= tolerances.length) = 2;
whereOnWall(abs(alongHit) <= tolerances.length) = 1;
flagReached = flagToward & flagOnWall;
reached = find(flagReached);
joins = [currentTime + timeStep(reached), reached, whereOnWall(reached)];
end % Ends fcn_INTERNAL_findJoins

%% fcn_INTERNAL_applyEvent
function [loops, newPoints, walls, merges] = fcn_INTERNAL_applyEvent(loops, walls, thisEvent, currentTime, tolerances, parallelWeightRule)
% Applies one event to its loop: removes a vanished wall (type 1), splits
% the loop in two (type 2), turns a finished line segment into a point
% (type 3), or joins it with another loop (type 4). Loops left with too few walls become points. Where the event
% brings two walls of different weights onto one line, they are merged
% into a new wall (walls grows by one); merges lists each merge as
% [time edgeA edgeB mergedWeight].
newPoints = zeros(0,2);
merges = zeros(0,4);
thisLoop = loops(thisEvent.loop);
Nvertices = numel(thisLoop.walls);
switch thisEvent.type
    case 3
        % The two ends of the segment have met
        newPoints = mean(thisLoop.pos,1);
        loops(thisEvent.loop) = [];
        return

    case 1
        % Wall j (from vertex j to vertex j+1) has shrunk to length 0. It is
        % removed; vertex j goes, and vertex j+1 becomes the meeting point
        % of wall j-1 and wall j+1
        jth = thisEvent.j;
        nextVertex = mod(jth,Nvertices)+1;
        meetingPoint = mean(thisLoop.pos([jth nextVertex],:),1);
        removedWall = thisLoop.walls(jth);
        wallBefore = thisLoop.walls(mod(jth-2,Nvertices)+1);
        wallAfter  = thisLoop.walls(nextVertex);
        newLoop = thisLoop;
        % (With holes, walls before and after can be one and the same wall:
        % it was split round a hole, and its two parts meet again behind it.
        % The loop then goes on, with a vertex in the middle of that wall)
        if Nvertices<=3
            if Nvertices==3 && fcn_INTERNAL_areOpposite(walls, wallBefore, wallAfter, tolerances)
                % Two walls on top of each other are left: kept, to become
                % a line segment
            else
                newPoints = meetingPoint;   % the loop has shrunk to a point
                loops(thisEvent.loop) = [];
                return
            end
        end
        [kind, position, velocity, capWall] = fcn_INTERNAL_makeVertex(walls, wallBefore, wallAfter, meetingPoint, removedWall, currentTime, tolerances);
        newLoop.kind(nextVertex)  = kind;
        newLoop.pos(nextVertex,:) = position;
        newLoop.vel(nextVertex,:) = velocity;
        newLoop.cap(nextVertex)   = capWall;
        keptRows = setdiff(1:Nvertices, jth);
        newLoop = fcn_INTERNAL_keepRows(newLoop, keptRows);
        if kind==4
            % Two walls of different weights now lie on one line: merge them
            [newLoop, walls, merges] = fcn_INTERNAL_mergeWallsAt(newLoop, walls, find(keptRows==nextVertex), currentTime, tolerances, parallelWeightRule);
        end
        loops(thisEvent.loop) = newLoop;

    case 2
        % Reflex corner j (between walls a and b) has reached wall e (wall
        % number k in the loop) at hitPoint: inside the wall, at its start
        % (vertex k) or at its end (vertex k+1). The loop is split there
        % into a loop starting with wall b, and one ending with wall a.
        jth = thisEvent.j;
        kth = thisEvent.k;
        wallA = thisLoop.walls(mod(jth-2,Nvertices)+1);
        wallB = thisLoop.walls(jth);
        hitPoint = thisLoop.pos(jth,:);
        switch thisEvent.where
            case 0 % inside wall e: e is in both new loops
                rowsFirst  = fcn_INTERNAL_cyclicRange(jth, kth, Nvertices);
                rowsSecond = fcn_INTERNAL_cyclicRange(kth, mod(jth-2,Nvertices)+1, Nvertices);
            case 2 % at the end of wall e (vertex k+1)
                rowsFirst  = fcn_INTERNAL_cyclicRange(jth, kth, Nvertices);
                rowsSecond = fcn_INTERNAL_cyclicRange(mod(kth,Nvertices)+1, mod(jth-2,Nvertices)+1, Nvertices);
            otherwise % at the start of wall e (vertex k)
                rowsFirst  = fcn_INTERNAL_cyclicRange(jth, mod(kth-2,Nvertices)+1, Nvertices);
                rowsSecond = fcn_INTERNAL_cyclicRange(kth, mod(jth-2,Nvertices)+1, Nvertices);
        end

        % The first loop: walls b ... (e, or the wall before e); its first
        % vertex is new, between its last wall and wall b, capped by a
        firstLoop = fcn_INTERNAL_keepRows(thisLoop, rowsFirst);
        [firstLoop, firstPoint, walls, firstMerges] = fcn_INTERNAL_closeNewLoop(firstLoop, walls, hitPoint, wallA, currentTime, tolerances, parallelWeightRule);

        % The second loop: walls (e, or the wall after e) ... a; its first
        % vertex is new, between wall a and its first wall, capped by b
        secondLoop = fcn_INTERNAL_keepRows(thisLoop, rowsSecond);
        [secondLoop, secondPoint, walls, secondMerges] = fcn_INTERNAL_closeNewLoop(secondLoop, walls, hitPoint, wallB, currentTime, tolerances, parallelWeightRule);

        loops(thisEvent.loop) = [];
        newPoints = [firstPoint; secondPoint];
        merges = [firstMerges; secondMerges];
        if ~isempty(firstLoop) && ~isempty(secondLoop)
            % Two separate pieces now (this is a shape without holes: with
            % holes, fcn_INTERNAL_joinAndSplit does the splits)
            secondLoop.region = max([firstLoop.region loops.region]) + 1;
        end
        if ~isempty(firstLoop)
            loops(end+1) = firstLoop;
        end
        if ~isempty(secondLoop)
            loops(end+1) = secondLoop;
        end

end
end % Ends fcn_INTERNAL_applyEvent

%% fcn_INTERNAL_setVertex
function thisLoop = fcn_INTERNAL_setVertex(thisLoop, row, walls, wallA, wallB, meetingPoint, capCandidate, thisTime, tolerances)
% Puts a new vertex between walls A and B (fcn_INTERNAL_makeVertex) in a
% row of the loop
[thisLoop.kind(row), thisLoop.pos(row,:), thisLoop.vel(row,:), thisLoop.cap(row)] = ...
    fcn_INTERNAL_makeVertex(walls, wallA, wallB, meetingPoint, capCandidate, thisTime, tolerances);
end % Ends fcn_INTERNAL_setVertex

%% fcn_INTERNAL_mergeAllWalls
function [thisLoop, walls, merges] = fcn_INTERNAL_mergeAllWalls(thisLoop, walls, thisTime, tolerances, parallelWeightRule)
% Merges every pair of walls of different weights on one line in the loop
% (vertices of kind 4, fcn_INTERNAL_mergeWallsAt)
merges = zeros(0,4);
while any(thisLoop.kind==4)
    [thisLoop, walls, newMerges] = fcn_INTERNAL_mergeWallsAt(thisLoop, walls, find(thisLoop.kind==4,1), thisTime, tolerances, parallelWeightRule);
    merges = [merges; newMerges]; %#ok<AGROW>
end
end % Ends fcn_INTERNAL_mergeAllWalls

%% fcn_INTERNAL_joinAndSplit
function [loops, newPoints, walls, merges, unequalSqueezes] = fcn_INTERNAL_joinAndSplit(loops, walls, thisTime, tolerances, parallelWeightRule)
% For a shape with holes: does every join and split of one moment together,
% from the walls themselves, so that any number of corners may meet at one
% point (VertexSkeleton B044; the same method as fcn_INTERNAL_traceLoops of
% fcn_VSkel_polytopeMergeIntersectingVertices).
%   - Every wall is cut at the corners that lie on it.
%   - Two stretches of wall on top of each other, facing opposite ways, are a
%     strip with no width left: they become a line segment.
%   - The other stretches are followed from point to point. Where several
%     leave a point, the next one is the other side of the same patch of the
%     shape: the first one met turning clockwise from the stretch just walked,
%     looking back along it.
% Loops that touch nothing are left as they are.
newPoints = zeros(0,2);
merges = zeros(0,4);
unequalSqueezes = zeros(0,2);
segmentLoops = loops([loops.isSegment]);
areaLoops = loops(~[loops.isSegment]);
placeTolerance = 10*tolerances.length;

% Every corner of every loop in one list, and the stretch of wall that starts
% at each
NcornersEachLoop = arrayfun(@(thisLoop) numel(thisLoop.walls), areaLoops(:));
loopOfCorner = repelem((1:numel(areaLoops))', NcornersEachLoop);
loopOfCorner = loopOfCorner(:); % a column, also for one loop
positions = vertcat(areaLoops.pos);
wallOfEdge = vertcat(areaLoops.walls);
closingWalls = vertcat(areaLoops.cap); % for a corner that is a shut end (kind 3), the wall that closed it
closingWalls(vertcat(areaLoops.kind)~=3) = 0;
Ncorners = numel(wallOfEdge);
lastCorner = cumsum(NcornersEachLoop);
nextCorner = (2:Ncorners+1)';
nextCorner(lastCorner) = lastCorner - NcornersEachLoop + 1;
previousCorner = zeros(Ncorners,1);
previousCorner(nextCorner) = (1:Ncorners)';

% Corners at one place are one point, numbered by the first of them
pointOfCorner = zeros(Ncorners,1);
for ith_corner = 1:Ncorners
    if 0==pointOfCorner(ith_corner)
        flagHere = 0==pointOfCorner & sqrt(sum((positions - positions(ith_corner,:)).^2,2)) <= placeTolerance;
        pointOfCorner(flagHere) = ith_corner;
    end
end
pointNumbers = unique(pointOfCorner);

% Cut every wall at the points on it: rows [start end wall, corner it came from]
stretches = zeros(0,4);
flagTouched = accumarray(pointOfCorner,1,[Ncorners 1])>1; % points where corners meet
touchingLoops = unique(loopOfCorner(flagTouched(pointOfCorner)));
for ith_edge = 1:Ncorners
    startPoint = pointOfCorner(ith_edge);
    endPoint = pointOfCorner(nextCorner(ith_edge));
    if startPoint==endPoint
        continue % this wall has no length left
    end
    edgeVector = positions(endPoint,:) - positions(startPoint,:);
    fractionsAlong = min(max((positions(pointNumbers,:) - positions(startPoint,:))*edgeVector'/sum(edgeVector.^2),0),1);
    distances = sqrt(sum((positions(pointNumbers,:) - positions(startPoint,:) - fractionsAlong.*edgeVector).^2,2));
    flagOnEdge = distances<=placeTolerance & pointNumbers~=startPoint & pointNumbers~=endPoint;
    pointsOnEdge = pointNumbers(flagOnEdge);
    [~, walkOrder] = sort(fractionsAlong(flagOnEdge));
    pointsOnEdge = pointsOnEdge(walkOrder);
    if ~isempty(pointsOnEdge)
        touchingLoops = [touchingLoops; loopOfCorner(ith_edge); loopOfCorner(ismember(pointOfCorner, pointsOnEdge))]; %#ok<AGROW>
    end
    pointsInOrder = [startPoint; pointsOnEdge(:); endPoint];
    Nstretches = numel(pointsInOrder) - 1;
    stretches = [stretches; pointsInOrder(1:end-1) pointsInOrder(2:end) repmat([wallOfEdge(ith_edge) ith_edge],Nstretches,1)]; %#ok<AGROW>
end
touchingLoops = unique(touchingLoops);
newLoops = areaLoops(setdiff(1:numel(areaLoops), touchingLoops));
stretches = stretches(ismember(loopOfCorner(stretches(:,4)), touchingLoops),:);

% Take out the pairs of stretches on top of each other: line segments
Nstretches = size(stretches,1);
flagLeft = true(Nstretches,1);
for ith_stretch = 1:Nstretches
    if ~flagLeft(ith_stretch)
        continue
    end
    facing = find(flagLeft & stretches(:,1)==stretches(ith_stretch,2) & stretches(:,2)==stretches(ith_stretch,1),1);
    if isempty(facing)
        continue
    end
    flagLeft([ith_stretch facing]) = false;
    newSegment = fcn_INTERNAL_segmentBetween(stretches(ith_stretch,:), stretches(facing,:), positions, pointOfCorner, nextCorner, previousCorner, wallOfEdge, closingWalls, walls);
    segmentLoops(end+1) = newSegment; %#ok<AGROW>
    if abs(diff(walls.weights(newSegment.walls))) > 1E-12*max(walls.weights)
        unequalSqueezes(end+1,:) = newSegment.walls'; %#ok<AGROW>
    end
end

% The stretch that follows each one
left = find(flagLeft);
nextStretch = zeros(Nstretches,1);
for thisStretch = reshape(left,1,[])
    leaving = left(stretches(left,1)==stretches(thisStretch,2));
    if numel(leaving)>1
        backDirection = -walls.directions(stretches(thisStretch,3),:);
        turns = zeros(numel(leaving),1);
        for ith_leaving = 1:numel(leaving)
            outDirection = walls.directions(stretches(leaving(ith_leaving),3),:);
            turns(ith_leaving) = mod(atan2(outDirection(1)*backDirection(2) - outDirection(2)*backDirection(1), sum(outDirection.*backDirection)), 2*pi);
        end
        [~, nearestOne] = min(turns);
        leaving = leaving(nearestOne);
    end
    nextStretch(thisStretch) = leaving;
end

% Follow them. Two stretches of one wall in a row are one wall again
flagToWalk = flagLeft;
for firstStretch = reshape(left,1,[])
    walk = zeros(0,1);
    thisStretch = firstStretch;
    while flagToWalk(thisStretch)
        flagToWalk(thisStretch) = false;
        walk(end+1,1) = thisStretch; %#ok<AGROW>
        thisStretch = nextStretch(thisStretch);
    end
    if isempty(walk)
        continue
    end
    wallsInWalk = stretches(walk,3);
    flagNewWall = wallsInWalk ~= wallsInWalk([end 1:end-1]);
    walk = walk(flagNewWall);
    if numel(walk)<3
        newPoints = [newPoints; positions(stretches(firstStretch,1),:)]; %#ok<AGROW>
        continue
    end
    Nwalls = numel(walk);
    thisLoop = fcn_INTERNAL_emptyLoop;
    thisLoop.walls = stretches(walk,3);
    thisLoop.kind  = ones(Nwalls,1);
    thisLoop.cap   = zeros(Nwalls,1);
    thisLoop.pos   = positions(stretches(walk,1),:);
    thisLoop.vel   = zeros(Nwalls,2);
    for ith_wall = 1:Nwalls
        wallBefore = thisLoop.walls(mod(ith_wall-2,Nwalls)+1);
        thisLoop = fcn_INTERNAL_setVertex(thisLoop, ith_wall, walls, wallBefore, thisLoop.walls(ith_wall), thisLoop.pos(ith_wall,:), wallBefore, thisTime, tolerances);
    end
    [thisLoop, walls, newMerges] = fcn_INTERNAL_mergeAllWalls(thisLoop, walls, thisTime, tolerances, parallelWeightRule);
    merges = [merges; newMerges]; %#ok<AGROW>
    newLoops(end+1) = thisLoop; %#ok<AGROW>
end

% Which loops bound one region: each outer loop, and the holes inside it. Loops
% may touch at this moment, so the corner to judge a hole by is the one
% furthest from the outer loop
loopAreas = arrayfun(@(thisLoop) fcn_INTERNAL_loopArea(thisLoop.pos), newLoops);
outerLoops = find(loopAreas>0);
for ith_outer = 1:numel(outerLoops)
    newLoops(outerLoops(ith_outer)).region = ith_outer;
end
for ith_hole = find(loopAreas<=0)
    smallestArea = inf;
    for ith_outer = 1:numel(outerLoops)
        outerPositions = newLoops(outerLoops(ith_outer)).pos;
        distances = fcn_INTERNAL_distanceToLoop(newLoops(ith_hole).pos, outerPositions);
        [~, furthest] = max(distances);
        if loopAreas(outerLoops(ith_outer))<smallestArea && inpolygon(newLoops(ith_hole).pos(furthest,1), newLoops(ith_hole).pos(furthest,2), outerPositions(:,1), outerPositions(:,2))
            smallestArea = loopAreas(outerLoops(ith_outer));
            newLoops(ith_hole).region = ith_outer;
        end
    end
end
loops = [reshape(segmentLoops,1,[]) reshape(newLoops,1,[])];
end % Ends fcn_INTERNAL_joinAndSplit

%% fcn_INTERNAL_segmentBetween
function newSegment = fcn_INTERNAL_segmentBetween(stretchP, stretchQ, positions, pointOfCorner, nextCorner, previousCorner, wallOfEdge, closingWalls, walls)
% The line segment left where stretch P of one wall and stretch Q of another
% lie on each other, facing opposite ways (rows [start end wall corner]).
% Each end moves toward the other at the weight of the wall that caps it (a
% chosen rule, design section 4.3): the wall that turns away there. If both
% walls end there, it is the one at the corner that landed (an inward
% corner of the shape), or the slower of the two if that does not decide
capWalls = {zeros(1,0), zeros(1,0)}; % at the start of P, and at its end
flagInward = {false(1,0), false(1,0)}; % is the corner between that wall and P or Q an inward one?
turn = @(wallA, wallB) walls.directions(wallA,1)*walls.directions(wallB,2) - walls.directions(wallA,2)*walls.directions(wallB,1);
if pointOfCorner(stretchP(4))==stretchP(1)
    capWalls{1}(end+1) = wallOfEdge(previousCorner(stretchP(4)));
    flagInward{1}(end+1) = turn(capWalls{1}(end), stretchP(3))<0;
end
if pointOfCorner(nextCorner(stretchQ(4)))==stretchP(1)
    capWalls{1}(end+1) = wallOfEdge(nextCorner(stretchQ(4)));
    flagInward{1}(end+1) = turn(stretchQ(3), capWalls{1}(end))<0;
end
if pointOfCorner(nextCorner(stretchP(4)))==stretchP(2)
    capWalls{2}(end+1) = wallOfEdge(nextCorner(stretchP(4)));
    flagInward{2}(end+1) = turn(stretchP(3), capWalls{2}(end))<0;
end
if pointOfCorner(stretchQ(4))==stretchP(2)
    capWalls{2}(end+1) = wallOfEdge(previousCorner(stretchQ(4)));
    flagInward{2}(end+1) = turn(capWalls{2}(end), stretchQ(3))<0;
end
% An end that was shut already: the wall that closed it is known
endCorners = [stretchP(4) nextCorner(stretchP(4))];
for ith_end = 1:2
    if pointOfCorner(endCorners(ith_end))==stretchP(ith_end) && closingWalls(endCorners(ith_end))>0
        capWalls{ith_end} = closingWalls(endCorners(ith_end));
    end
end
endSpeeds = zeros(1,2);
for ith_end = 1:2
    if isempty(capWalls{ith_end})
        capWalls{ith_end} = [stretchP(3) stretchQ(3)]; % both walls go on: a corner of another loop is here
        flagInward{ith_end} = false(1,2);
    end
    if numel(capWalls{ith_end})>1 && any(flagInward{ith_end}) && ~all(flagInward{ith_end})
        capWalls{ith_end} = capWalls{ith_end}(flagInward{ith_end});
    end
    endSpeeds(ith_end) = min(walls.weights(capWalls{ith_end}));
end
alongDirection = walls.directions(stretchP(3),:);
newSegment = fcn_INTERNAL_emptyLoop;
newSegment.isSegment = true;
newSegment.walls = [stretchP(3); stretchQ(3)];
newSegment.kind  = [3; 3];
newSegment.cap   = [0; 0];
newSegment.pos   = positions(stretchP(1:2),:);
newSegment.vel   = [endSpeeds(1)*alongDirection; -endSpeeds(2)*alongDirection];
end % Ends fcn_INTERNAL_segmentBetween

%% fcn_INTERNAL_loopArea
function loopArea = fcn_INTERNAL_loopArea(openLoop)
% The area inside an open loop: positive if it runs counter-clockwise,
% negative for a hole
openLoop = openLoop - openLoop(1,:); % so that a loop far from the origin loses no digits
loopArea = 0.5*sum(openLoop(:,1).*openLoop([2:end 1],2) - openLoop([2:end 1],1).*openLoop(:,2));
end % Ends fcn_INTERNAL_loopArea

%% fcn_INTERNAL_totalArea
function totalArea = fcn_INTERNAL_totalArea(loops)
% The area of the shape now: outer loops less holes
totalArea = 0;
for ith_loop = 1:numel(loops)
    if ~loops(ith_loop).isSegment
        totalArea = totalArea + fcn_INTERNAL_loopArea(loops(ith_loop).pos);
    end
end
end % Ends fcn_INTERNAL_totalArea

%% fcn_INTERNAL_distanceToLoop
function distances = fcn_INTERNAL_distanceToLoop(points, openLoop)
% The distance from each point to the nearest edge of an open loop
distances = inf(size(points,1),1);
for ith_edge = 1:size(openLoop,1)
    edgeStart  = openLoop(ith_edge,:);
    edgeVector = openLoop(mod(ith_edge,size(openLoop,1))+1,:) - edgeStart;
    fractionAlong = min(max((points - edgeStart)*edgeVector'/max(sum(edgeVector.^2),realmin),0),1);
    distances = min(distances, sqrt(sum((points - edgeStart - fractionAlong.*edgeVector).^2,2)));
end
end % Ends fcn_INTERNAL_distanceToLoop

%% fcn_INTERNAL_closeNewLoop
function [newLoop, newPoint, walls, merges] = fcn_INTERNAL_closeNewLoop(newLoop, walls, hitPoint, capCandidate, currentTime, tolerances, parallelWeightRule)
% A loop made by a split: its first vertex is replaced by the new vertex at
% the hit point, between its last wall and its first wall. A loop of one
% wall, or of two walls that are not on top of each other, is a point. If
% the new vertex joins two walls of different weights on one line, they
% are merged (see fcn_INTERNAL_mergeWallsAt).
newPoint = zeros(0,2);
merges = zeros(0,4);
Nvertices = numel(newLoop.walls);
if Nvertices<=1 || (Nvertices==2 && ~fcn_INTERNAL_areOpposite(walls, newLoop.walls(1), newLoop.walls(2), tolerances))
    newPoint = hitPoint;
    newLoop = [];
    return
end
[kind, position, velocity, capWall] = fcn_INTERNAL_makeVertex(walls, newLoop.walls(end), newLoop.walls(1), hitPoint, capCandidate, currentTime, tolerances);
newLoop.kind(1)  = kind;
newLoop.pos(1,:) = position;
newLoop.vel(1,:) = velocity;
newLoop.cap(1)   = capWall;
if kind==4
    [newLoop, walls, merges] = fcn_INTERNAL_mergeWallsAt(newLoop, walls, 1, currentTime, tolerances, parallelWeightRule);
end
end % Ends fcn_INTERNAL_closeNewLoop

%% fcn_INTERNAL_mergeWallsAt
function [thisLoop, walls, merges] = fcn_INTERNAL_mergeWallsAt(thisLoop, walls, row, thisTime, tolerances, parallelWeightRule)
% Vertex "row" of the loop sits between two walls, A (before it) and B
% (after it), that lie on one straight line, face the same way and have
% different weights. The weighted skeleton is not uniquely defined there
% (Biedl et al. 2015, section 4.1), so the two become one new wall: on the
% line they share now, moving in from now on at the weight the rule gives
% (Q120 A). The vertex goes; the corners at the two ends of the new wall
% get new velocities. If that brings another such pair together, it is
% merged too. merges lists each merge as [time edgeA edgeB mergedWeight],
% in input edge numbers.
merges = zeros(0,4);
rowsToMerge = row;
while ~isempty(rowsToMerge)
    row = rowsToMerge(1);
    Nvertices = numel(thisLoop.walls);
    previousRow = mod(row-2,Nvertices)+1;
    wallA = thisLoop.walls(previousRow);
    wallB = thisLoop.walls(row);
    % With three walls, the third must lie on top of these two (a strip
    % squeezed to zero width, one side of it in two parts)
    if Nvertices<3 || (Nvertices==3 && ~fcn_INTERNAL_areOpposite(walls, wallB, thisLoop.walls(mod(row,Nvertices)+1), tolerances))
        error('VSkel:weightedUnsupported','At time %.6g, two walls of different weights came to lie on one line in a part with only %.0f walls; this is not supported.',thisTime,Nvertices);
    end
    mergedWeight = fcn_INTERNAL_mergedWeight(walls.weights(wallA), walls.weights(wallB), parallelWeightRule);
    merges(end+1,:) = [thisTime walls.inputEdges(wallA) walls.inputEdges(wallB) mergedWeight]; %#ok<AGROW>

    % The new wall, on the line the two share now (the mean of their two
    % lines, which agree to rounding), moving at the merged weight
    newWall = numel(walls.weights) + 1;
    lineOffsetNow = 0.5*((walls.offsets(wallA) + walls.weights(wallA)*thisTime) + (walls.offsets(wallB) + walls.weights(wallB)*thisTime));
    walls.directions(newWall,:) = walls.directions(wallA,:);
    walls.normals(newWall,:)    = walls.normals(wallA,:);
    walls.offsets(newWall,1)    = lineOffsetNow - mergedWeight*thisTime;
    walls.weights(newWall,1)    = mergedWeight;
    walls.inputEdges(newWall,1) = walls.inputEdges(wallA);

    % Wall A becomes the new wall; the vertex between A and B, and wall B
    % (which starts there), go
    thisLoop.walls(previousRow) = newWall;
    thisLoop = fcn_INTERNAL_keepRows(thisLoop, setdiff(1:Nvertices, row));
    Nvertices = Nvertices - 1;

    % The vertices at the two ends of the new wall: the one before it (it
    % was previousRow) and the one after it (it was the row after B)
    startRow = mod(row-2,Nvertices)+1;
    endRow   = mod(row-1,Nvertices)+1;
    rowsToMerge = [];
    for thisRow = [startRow endRow]
        wallBefore = thisLoop.walls(mod(thisRow-2,Nvertices)+1);
        wallAfter  = thisLoop.walls(thisRow);
        [kind, position, velocity, capWall] = fcn_INTERNAL_makeVertex(walls, wallBefore, wallAfter, thisLoop.pos(thisRow,:), thisLoop.cap(thisRow), thisTime, tolerances);
        thisLoop.kind(thisRow)  = kind;
        thisLoop.pos(thisRow,:) = position;
        thisLoop.vel(thisRow,:) = velocity;
        thisLoop.cap(thisRow)   = capWall;
        if kind==4
            rowsToMerge(end+1) = thisRow; %#ok<AGROW>
        end
    end
    % Only one merge at a time: rows move when a vertex is removed
    rowsToMerge = rowsToMerge(1:min(1,end));
end
end % Ends fcn_INTERNAL_mergeWallsAt

%% fcn_INTERNAL_mergedWeight
function mergedWeight = fcn_INTERNAL_mergedWeight(weightA, weightB, parallelWeightRule)
% The weight of one wall merged from two of different weights (Q120 A)
switch parallelWeightRule
    case 'max'
        mergedWeight = max(weightA, weightB);
    case 'min'
        mergedWeight = min(weightA, weightB);
    otherwise % 'average'
        mergedWeight = (weightA + weightB)/2;
end
end % Ends fcn_INTERNAL_mergedWeight

%% fcn_INTERNAL_areOpposite
function flagOpposite = fcn_INTERNAL_areOpposite(walls, wallA, wallB, tolerances)
% True if walls A and B are parallel and face opposite ways
directionA = walls.directions(wallA,:);
directionB = walls.directions(wallB,:);
flagOpposite = abs(directionA(1)*directionB(2) - directionA(2)*directionB(1)) <= tolerances.angle ...
    && sum(directionA.*directionB) < 0;
end % Ends fcn_INTERNAL_areOpposite

%% fcn_INTERNAL_cyclicRange
function rows = fcn_INTERNAL_cyclicRange(firstRow, lastRow, Nrows)
% The rows from firstRow to lastRow, wrapping past Nrows back to 1
if lastRow>=firstRow
    rows = firstRow:lastRow;
else
    rows = [firstRow:Nrows 1:lastRow];
end
end % Ends fcn_INTERNAL_cyclicRange

%% fcn_INTERNAL_keepRows
function thisLoop = fcn_INTERNAL_keepRows(thisLoop, rows)
% Keeps only the given vertices (and the walls that start at them), in
% the given order
thisLoop.walls = thisLoop.walls(rows);
thisLoop.kind  = thisLoop.kind(rows);
thisLoop.cap   = thisLoop.cap(rows);
thisLoop.pos   = thisLoop.pos(rows,:);
thisLoop.vel   = thisLoop.vel(rows,:);
end % Ends fcn_INTERNAL_keepRows

%% fcn_INTERNAL_finishSqueezedLoops
function [loops, newPoints, unequalSqueezes, walls, merges, flagPartSqueezed] = fcn_INTERNAL_finishSqueezedLoops(loops, walls, tolerances, thisTime, parallelWeightRule)
% After the events at one time: a loop whose vertices all lie on one line
% (squeezed to zero width) becomes line segments, one between each pair
% of neighbouring vertices along the line (as the library does where a
% vertex sits in the middle). Each end moves toward the other at the
% weight of the wall that capped it (for a vertex on a straight line, the
% weight of its walls). A segment of length 0 is a point. A loop that is
% squeezed in one part but still has area elsewhere is closed up there
% (fcn_INTERNAL_closeSqueezedPart): that part becomes a line segment, and
% the rest goes on (flagPartSqueezed is then true; merges lists any walls
% merged by it).
% unequalSqueezes lists [forwardWall backwardWall] for each segment whose
% two walls (which met head-on) have different weights: no source says
% how its ends should move then (design section 4.3).
newPoints = zeros(0,2);
unequalSqueezes = zeros(0,2);
merges = zeros(0,4);
flagPartSqueezed = false;
keptLoops = loops([]);
for ith_loop = 1:numel(loops)
    thisLoop = loops(ith_loop);
    if thisLoop.isSegment
        keptLoops(end+1) = thisLoop; %#ok<AGROW>
        continue
    end
    [flagSqueezed, lineWall] = fcn_INTERNAL_isSqueezed(thisLoop, walls, tolerances);
    while ~flagSqueezed && any(thisLoop.kind==3)
        % Squeezed in one part only: close up that part
        flagPartSqueezed = true;
        [thisLoop, newSegment, walls, newMerges] = fcn_INTERNAL_closeSqueezedPart(thisLoop, walls, tolerances, thisTime, parallelWeightRule);
        merges = [merges; newMerges]; %#ok<AGROW>
        if ~isempty(newSegment)
            keptLoops(end+1) = newSegment; %#ok<AGROW>
            if abs(diff(walls.weights(newSegment.walls))) > 1E-12*max(walls.weights)
                unequalSqueezes(end+1,:) = newSegment.walls'; %#ok<AGROW>
            end
        end
        if isempty(thisLoop)
            break
        end
        [flagSqueezed, lineWall] = fcn_INTERNAL_isSqueezed(thisLoop, walls, tolerances);
    end
    if isempty(thisLoop)
        continue
    end
    if ~flagSqueezed
        keptLoops(end+1) = thisLoop; %#ok<AGROW>
        continue
    end
    Nvertices = numel(thisLoop.walls);
    lineDirection = walls.directions(lineWall,:);

    % The break points along the line, and the speed each end moves at
    alongValues = thisLoop.pos*lineDirection';
    endSpeeds = zeros(Nvertices,1);
    for jth = 1:Nvertices
        switch thisLoop.kind(jth)
            case 3
                if thisLoop.cap(jth)==0
                    error('VSkel:weightedUnsupported','The end of a squeezed part has no capping wall; this is not supported.');
                end
                endSpeeds(jth) = walls.weights(thisLoop.cap(jth));
            case 2
                endSpeeds(jth) = walls.weights(thisLoop.walls(jth));
            otherwise
                % A corner next to a wall of length 0 that is still there:
                % the speed of whichever of its walls crosses the line
                previousWall = thisLoop.walls(mod(jth-2,Nvertices)+1);
                if fcn_INTERNAL_isAlong(walls, previousWall, lineDirection, tolerances)
                    endSpeeds(jth) = walls.weights(thisLoop.walls(jth));
                else
                    endSpeeds(jth) = walls.weights(previousWall);
                end
        end
    end
    [alongValues, sortOrder] = sort(alongValues);
    endSpeeds = endSpeeds(sortOrder);
    sortedPositions = thisLoop.pos(sortOrder,:);
    % Break points at one place are one break point
    flagNew = [true; diff(alongValues) > tolerances.length];
    groupNumber = cumsum(flagNew);
    breakPositions = sortedPositions(flagNew,:);
    breakSpeeds = accumarray(groupNumber, endSpeeds, [], @min);

    if size(breakPositions,1)==1
        newPoints = [newPoints; breakPositions]; %#ok<AGROW>
        continue
    end
    for ith_piece = 1:size(breakPositions,1)-1
        % The two walls this segment lies on: the one pointing along the
        % line (its face from end 1 to end 2) and the one facing it
        [forwardWall, backwardWall] = fcn_INTERNAL_wallsUnderSegment(thisLoop, walls, lineWall, lineDirection, ...
            mean(alongValues([find(groupNumber==ith_piece,1) find(groupNumber==ith_piece+1,1)])), tolerances);
        segmentLoop = fcn_INTERNAL_emptyLoop;
        segmentLoop.isSegment = true;
        segmentLoop.walls = [forwardWall; backwardWall];
        segmentLoop.kind  = [3; 3];
        segmentLoop.cap   = [0; 0];
        segmentLoop.pos   = breakPositions(ith_piece+[0 1],:);
        segmentLoop.vel   = [breakSpeeds(ith_piece)*lineDirection; -breakSpeeds(ith_piece+1)*lineDirection];
        keptLoops(end+1) = segmentLoop; %#ok<AGROW>
        if abs(walls.weights(forwardWall) - walls.weights(backwardWall)) > 1E-12*max(walls.weights)
            unequalSqueezes(end+1,:) = [forwardWall backwardWall]; %#ok<AGROW>
        end
    end
end
loops = keptLoops;
end % Ends fcn_INTERNAL_finishSqueezedLoops

%% fcn_INTERNAL_isSqueezed
function [flagSqueezed, lineWall] = fcn_INTERNAL_isSqueezed(thisLoop, walls, tolerances)
% True if every vertex of the loop is on the line of its longest wall,
% lineWall
wallLengths = sqrt(sum((thisLoop.pos([2:end 1],:) - thisLoop.pos).^2,2));
[~, longestWall] = max(wallLengths);
lineWall = thisLoop.walls(longestWall);
distancesFromLine = (thisLoop.pos - thisLoop.pos(longestWall,:))*walls.normals(lineWall,:)';
flagSqueezed = all(abs(distancesFromLine) <= 10*tolerances.length);
end % Ends fcn_INTERNAL_isSqueezed

%% fcn_INTERNAL_closeSqueezedPart
function [thisLoop, newSegment, walls, merges] = fcn_INTERNAL_closeSqueezedPart(thisLoop, walls, tolerances, thisTime, parallelWeightRule)
% Closes up one part of a loop where two walls lie on top of each other.
% Vertex v (of kind 3) is the shut end of that part, between the walls
% p (coming in, from vertex b) and q (going out, to vertex a), which face
% each other. They lie on top of each other from v to the nearer of b and
% a: the open end. That stretch becomes a line segment (newSegment, [] if
% it has no length), and the loop goes on without it, with one new vertex
% at the open end.
%
% The segment's ends move as those of any other segment (a chosen rule,
% design section 4.3): each at the weight of the wall that capped it. At
% the open end that is the wall that turns away there; if both walls end
% there, the slower of the two.
newSegment = [];
merges = zeros(0,4);
Nvertices = numel(thisLoop.walls);
rowV = find(thisLoop.kind==3,1);
rowB = mod(rowV-2,Nvertices)+1;
rowA = mod(rowV,Nvertices)+1;
wallP = thisLoop.walls(rowB);
wallQ = thisLoop.walls(rowV);
wallBeforeP = thisLoop.walls(mod(rowB-2,Nvertices)+1);
wallAfterQ  = thisLoop.walls(rowA);
lengthP = norm(thisLoop.pos(rowV,:) - thisLoop.pos(rowB,:));
lengthQ = norm(thisLoop.pos(rowV,:) - thisLoop.pos(rowA,:));

% What is left at the open end: the walls that meet there, the row their
% vertex goes in, the rows that go, and the wall that caps what is left,
% if that is squeezed too
if abs(lengthP - lengthQ) <= 10*tolerances.length
    % Both walls end there, and both go
    openEnd    = thisLoop.pos(rowA,:);
    openSpeed  = min(walls.weights([wallBeforeP wallAfterQ]));
    newRow     = rowA;
    rowsToDrop = [rowB rowV];
    wallsLeft  = [wallBeforeP wallAfterQ];
    capWall    = wallP;
    if walls.weights(wallQ) < walls.weights(wallP)
        capWall = wallQ;
    end
elseif lengthP < lengthQ
    % Wall p ends there; wall q goes on
    openEnd    = thisLoop.pos(rowB,:);
    openSpeed  = walls.weights(wallBeforeP);
    newRow     = rowV;
    rowsToDrop = rowB;
    wallsLeft  = [wallBeforeP wallQ];
    capWall    = wallP;
else
    % Wall q ends there; wall p goes on
    openEnd    = thisLoop.pos(rowA,:);
    openSpeed  = walls.weights(wallAfterQ);
    newRow     = rowA;
    rowsToDrop = rowV;
    wallsLeft  = [wallP wallAfterQ];
    capWall    = wallQ;
end

if min(lengthP,lengthQ) > 10*tolerances.length
    if thisLoop.cap(rowV)==0
        error('VSkel:weightedUnsupported','The end of a squeezed part has no capping wall; this is not supported.');
    end
    alongDirection = walls.directions(wallP,:); % from the open end to the shut end
    newSegment = fcn_INTERNAL_emptyLoop;
    newSegment.isSegment = true;
    newSegment.walls = [wallP; wallQ];
    newSegment.kind  = [3; 3];
    newSegment.cap   = [0; 0];
    newSegment.pos   = [openEnd; thisLoop.pos(rowV,:)];
    newSegment.vel   = [openSpeed*alongDirection; -walls.weights(thisLoop.cap(rowV))*alongDirection];
end

% Fewer than two walls left, or two that do not lie on each other: nothing
Nleft = Nvertices - numel(rowsToDrop);
if Nleft<2 || (Nleft==2 && ~fcn_INTERNAL_areOpposite(walls, wallsLeft(1), wallsLeft(2), tolerances))
    thisLoop = [];
    return
end
thisLoop = fcn_INTERNAL_setVertex(thisLoop, newRow, walls, wallsLeft(1), wallsLeft(2), openEnd, capWall, thisTime, tolerances);
thisLoop = fcn_INTERNAL_keepRows(thisLoop, setdiff(1:Nvertices, rowsToDrop));
[thisLoop, walls, merges] = fcn_INTERNAL_mergeAllWalls(thisLoop, walls, thisTime, tolerances, parallelWeightRule);
end % Ends fcn_INTERNAL_closeSqueezedPart

%% fcn_INTERNAL_noteUncertain
function skeletonInfo = fcn_INTERNAL_noteUncertain(skeletonInfo, warningID, reasonText, warningText)
% Marks the run as uncertain for this reason. The first time a run meets
% this kind of case, its reason is listed and a warning is given; later
% cases of the same kind are only listed in their table (Q094 A).
skeletonInfo.Zone = 'uncertain';
if ~any(skeletonInfo.Reasons == reasonText)
    skeletonInfo.Reasons(end+1,1) = reasonText;
    warning('on','backtrace');
    warning(warningID, '%s', warningText);
end
end % Ends fcn_INTERNAL_noteUncertain

%% fcn_INTERNAL_noteMerges
function skeletonInfo = fcn_INTERNAL_noteMerges(skeletonInfo, newMerges, parallelWeightRule)
% Lists merges of parallel walls of different weights (rows [time edgeA
% edgeB mergedWeight]) and warns about the first
if isempty(newMerges)
    return
end
skeletonInfo.Merges = [skeletonInfo.Merges; newMerges];
firstMerge = newMerges(1,:);
skeletonInfo = fcn_INTERNAL_noteUncertain(skeletonInfo, 'VSkel:weightedParallelMerged', ...
    "Parallel walls of different weights merged (ParallelWeightRule)", ...
    sprintf(['At time %.6g, edges %.0f and %.0f, of different weights, lie on one straight line: the weighted skeleton is not uniquely defined there (Biedl et al. 2015). ' ...
    'They were merged into one wall of weight %g (ParallelWeightRule ''%s''). Every merge is listed in skeletonInfo.Merges.'], ...
    firstMerge(1), firstMerge(2), firstMerge(3), firstMerge(4), parallelWeightRule));
end % Ends fcn_INTERNAL_noteMerges

%% fcn_INTERNAL_noteUnequalSqueezes
function skeletonInfo = fcn_INTERNAL_noteUnequalSqueezes(skeletonInfo, unequalSqueezes, thisTime, walls)
% Lists line segments left where walls of different weights met head-on
% (rows [forwardWall backwardWall], wall numbers) and warns about the first
if isempty(unequalSqueezes)
    return
end
newRows = [thisTime*ones(size(unequalSqueezes,1),1) walls.inputEdges(unequalSqueezes(:,1)) walls.inputEdges(unequalSqueezes(:,2))];
skeletonInfo.UnequalSqueezes = [skeletonInfo.UnequalSqueezes; newRows];
skeletonInfo = fcn_INTERNAL_noteUncertain(skeletonInfo, 'VSkel:weightedUnequalSqueeze', ...
    "Walls of different weights met head-on", ...
    sprintf(['At time %.6g, edges %.0f and %.0f (weights %g and %g) met head-on, leaving a line segment. Its ends move at the weights of the walls that capped them, as with equal weights, ' ...
    'but no source confirms this for different weights. Every case is listed in skeletonInfo.UnequalSqueezes.'], ...
    thisTime, newRows(1,2), newRows(1,3), walls.weights(unequalSqueezes(1,1)), walls.weights(unequalSqueezes(1,2))));
end % Ends fcn_INTERNAL_noteUnequalSqueezes

%% fcn_INTERNAL_noteNearlyParallel
function skeletonInfo = fcn_INTERNAL_noteNearlyParallel(skeletonInfo, loops, walls, nearlyParallelDegrees, tolerances)
% Lists every corner between two walls of different weights that face
% nearly the same way, at an angle under nearlyParallelDegrees (Q092 A):
% the corner then moves very fast (its speed grows like 1 over the sine of
% the angle), so its place is less accurate. Each pair of input edges is
% listed once; the first is warned about.
sineLimit = sind(nearlyParallelDegrees);
newRows = zeros(0,4);
for ith_loop = 1:numel(loops)
    thisLoop = loops(ith_loop);
    if thisLoop.isSegment
        continue
    end
    Nvertices = numel(thisLoop.walls);
    for jth = find(thisLoop.kind==1)'
        wallA = thisLoop.walls(mod(jth-2,Nvertices)+1);
        wallB = thisLoop.walls(jth);
        if abs(walls.weights(wallA) - walls.weights(wallB)) <= 1E-12*max(walls.weights)
            continue
        end
        directionA = walls.directions(wallA,:);
        directionB = walls.directions(wallB,:);
        sineAngle = abs(directionA(1)*directionB(2) - directionA(2)*directionB(1));
        if sineAngle >= sineLimit || sineAngle <= tolerances.angle || directionA*directionB' <= 0
            continue
        end
        edgePair = sort([walls.inputEdges(wallA) walls.inputEdges(wallB)]);
        alreadyListed = ~isempty(skeletonInfo.NearlyParallel) && any(all(skeletonInfo.NearlyParallel(:,1:2)==edgePair,2));
        alreadyNew    = ~isempty(newRows) && any(all(newRows(:,1:2)==edgePair,2));
        if alreadyListed || alreadyNew
            continue
        end
        newRows(end+1,:) = [edgePair asind(sineAngle) norm(thisLoop.vel(jth,:))]; %#ok<AGROW>
    end
end
if isempty(newRows)
    return
end
skeletonInfo.NearlyParallel = [skeletonInfo.NearlyParallel; newRows];
skeletonInfo = fcn_INTERNAL_noteUncertain(skeletonInfo, 'VSkel:weightedNearlyParallel', ...
    "Nearly parallel walls of different weights", ...
    sprintf(['Edges %.0f and %.0f, of different weights, meet at %.3g degrees (under %g): the corner between them moves at %.3g, so its place is less accurate. ' ...
    'Every such pair is listed in skeletonInfo.NearlyParallel.'], ...
    newRows(1,1), newRows(1,2), newRows(1,3), nearlyParallelDegrees, newRows(1,4)));
end % Ends fcn_INTERNAL_noteNearlyParallel

%% fcn_INTERNAL_wallsUnderSegment
function [forwardWall, backwardWall] = fcn_INTERNAL_wallsUnderSegment(thisLoop, walls, lineWall, lineDirection, middleAlong, tolerances)
% For a loop squeezed onto a line: the wall of the loop pointing along the
% line (forwardWall) and the wall pointing the other way (backwardWall)
% that both cover the point middleAlong (measured along the line). Walls
% that cross the line (corners next to a wall of length 0) are skipped. If
% none is found, lineWall is used. These only record which walls a line
% segment lies on (for wallIndex); the segment's motion does not use them.
Nvertices = numel(thisLoop.walls);
forwardWall  = lineWall;
backwardWall = lineWall;
flagForwardFound  = false;
flagBackwardFound = false;
for jth = 1:Nvertices
    thisWall = thisLoop.walls(jth);
    if ~fcn_INTERNAL_isAlong(walls, thisWall, lineDirection, tolerances)
        continue
    end
    startAlong = thisLoop.pos(jth,:)*lineDirection';
    endAlong   = thisLoop.pos(mod(jth,Nvertices)+1,:)*lineDirection';
    if middleAlong < min(startAlong,endAlong) - tolerances.length || middleAlong > max(startAlong,endAlong) + tolerances.length
        continue
    end
    if walls.directions(thisWall,:)*lineDirection' > 0
        if ~flagForwardFound
            forwardWall = thisWall;
            flagForwardFound = true;
        end
    elseif ~flagBackwardFound
        backwardWall = thisWall;
        flagBackwardFound = true;
    end
end
end % Ends fcn_INTERNAL_wallsUnderSegment

%% fcn_INTERNAL_isAlong
function flagAlong = fcn_INTERNAL_isAlong(walls, thisWall, lineDirection, tolerances)
% True if the wall is parallel to the line (either way)
thisDirection = walls.directions(thisWall,:);
flagAlong = abs(thisDirection(1)*lineDirection(2) - thisDirection(2)*lineDirection(1)) <= tolerances.angle;
end % Ends fcn_INTERNAL_isAlong

%% fcn_INTERNAL_piecesForOutput
function pieces = fcn_INTERNAL_piecesForOutput(loops, finishedPoints, walls)
% The pieces of one depth in the library's form: each region (an outer
% loop with its holes) or line segment as Vertices, Faces and
% vector_direction_of_unit_cut, then each point that has just finished.
% wallIndex gives, for each face, the input edge it lies on (in a loop,
% face j runs from vertex j to vertex j+1, on wall j of the loop), and
% wallWeight that wall's weight (the merged one, for a merged wall).

% The loops of each piece, outer loop first (the only one with a positive
% area); pieces in the order of their first loop
loopsOfPiece = cell(1,0);
flagPlaced = false(1,numel(loops));
for ith_loop = 1:numel(loops)
    if flagPlaced(ith_loop)
        continue
    end
    loopsHere = ith_loop;
    if ~loops(ith_loop).isSegment
        loopsHere = find([loops.region]==loops(ith_loop).region & ~[loops.isSegment]);
        if ~isscalar(loopsHere)
            [~, outerLoop] = max(arrayfun(@(oneLoop) fcn_INTERNAL_loopArea(oneLoop.pos), loops(loopsHere)));
            loopsHere = [loopsHere(outerLoop) loopsHere([1:outerLoop-1 outerLoop+1:end])];
        end
    end
    flagPlaced(loopsHere) = true;
    loopsOfPiece{end+1} = loopsHere; %#ok<AGROW>
end

NpiecesWithFaces = numel(loopsOfPiece);
Npieces = NpiecesWithFaces + size(finishedPoints,1);
pieces = struct('Vertices',cell(1,Npieces),'Faces',[],'vector_direction_of_unit_cut',[],'wallIndex',[],'wallWeight',[]);
for ith_piece = 1:NpiecesWithFaces
    loopsHere = loops(loopsOfPiece{ith_piece});
    pieceFaces = zeros(0,2);
    for ith_loop = 1:numel(loopsHere)
        Nvertices = numel(loopsHere(ith_loop).walls);
        pieceFaces = [pieceFaces; size(pieceFaces,1) + [(1:Nvertices)' [2:Nvertices 1]']]; %#ok<AGROW>
    end
    pieceWalls = vertcat(loopsHere.walls);
    pieces(ith_piece).Vertices = vertcat(loopsHere.pos);
    pieces(ith_piece).Faces = pieceFaces;
    pieces(ith_piece).vector_direction_of_unit_cut = vertcat(loopsHere.vel);
    pieces(ith_piece).wallIndex = walls.inputEdges(pieceWalls(:));
    pieces(ith_piece).wallWeight = walls.weights(pieceWalls(:));
end
for ith_point = 1:size(finishedPoints,1)
    pieces(NpiecesWithFaces+ith_point).Vertices = finishedPoints(ith_point,:);
    pieces(NpiecesWithFaces+ith_point).Faces = zeros(0,2);
    pieces(NpiecesWithFaces+ith_point).vector_direction_of_unit_cut = [0 0];
    pieces(NpiecesWithFaces+ith_point).wallIndex = zeros(0,1);
    pieces(NpiecesWithFaces+ith_point).wallWeight = zeros(0,1);
end
end % Ends fcn_INTERNAL_piecesForOutput
