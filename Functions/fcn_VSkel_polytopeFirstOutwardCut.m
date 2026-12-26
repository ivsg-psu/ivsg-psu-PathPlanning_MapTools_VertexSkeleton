function firstOutwardCut = fcn_VSkel_polytopeFirstOutwardCut(vertexSkeleton, options)
% fcn_VSkel_polytopeFirstOutwardCut
% Finds how far a shape can be grown outward by the simple rule for a
% negative cut before that rule stops being exact. For a cut c below 0,
% the plotting tools move each original corner by c times its unit-cut
% vector (vertexSkeleton(1).polytope(k).vector_direction_of_unit_cut),
% which moves every wall outward by exactly -c (the mitered outward
% offset). On a shape with inward corners (notches), the walls beside a
% notch get shorter as the shape grows, and two parts of the outline can
% grow toward each other. Where the first wall reaches zero length, or the
% first corner reaches another wall, the outline would start to cross
% itself. That cut, the first outward event, is returned. A shape with no
% inward corners has none (-Inf). Corners and walls move in straight lines
% as the cut changes, so the answer is exact and quick. (Separate pieces
% growing into each other are not counted: they overlap, but no outline
% crosses itself.)
%
% FORMAT:
%
%       firstOutwardCut = fcn_VSkel_polytopeFirstOutwardCut(vertexSkeleton, (FigNum=figNum))
%
%      The optional input is given as a Name=Value pair after the required
%      input.
%
% INPUTS:
%
%      vertexSkeleton: the skeleton structure, as given by
%      fcn_VSkel_polytopeFindVertexSkeleton. Only its first depth (the
%      original shape) is used: vertexSkeleton(1).polytope(k) with the
%      fields Vertices, Faces and vector_direction_of_unit_cut.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot the original shape (black) and its
%      outline at the first outward event (dashed). If empty (the
%      default), no plot is made. If set to -1, skips any input checking
%      or debugging, and makes no plot.
%
% OUTPUTS:
%
%      firstOutwardCut: a negative number, the cut at which, as the shape
%      grows outward, the first wall shrinks to zero length or the first
%      corner reaches another wall of its piece; -Inf if neither ever
%      happens (a convex shape).
%
% DEPENDENCIES:
%
%      fcn_VSkel_polytopeLoopsFromFaces (for the plot only)
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_VSkel_polytopeFirstOutwardCut for a full test suite.
%
% This function was written on 2026_12_15 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - wrote the code, for negative cuts in the plotting tools (VertexSkeleton
%   % W020, D041: measured exact against polybuffer's outward offset up to
%   % this cut)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - IVSG function template v1.1 line; the plot already gave its axes
%   % handle to every plotting call, so nothing else changed
%   % (VertexSkeleton W030, Q090 A)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TO-DO lists the lines no test runs (coverage, VertexSkeleton W014); no code changed
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - also finds two parts of one outline growing into each other, the rule
%   % first written inside fcn_VSkel_shapeAtExpansion, which now calls this
%   % function (VertexSkeleton B036, Q176 A)

% TO-DO:
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu
% - 2D only
% - Not run by any test (coverage 2026-12-15, W014): lines 112-114, 206 (debug printing); left as they are


% Declare the inputs. This block only names the inputs and sets the
% option defaults: it has no class, size, or validator checks, so it
% adds little time to each call. The real input checks are in the
% gated section below, which can be skipped with FigNum=-1 or with
% the MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS environment variable.
arguments
    vertexSkeleton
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

        % Check the vertexSkeleton input: a structure whose first depth has
        % the three fields
        if ~isstruct(vertexSkeleton) || ~isfield(vertexSkeleton,'polytope') || isempty(vertexSkeleton) ...
                || ~all(isfield(vertexSkeleton(1).polytope,{'Vertices','Faces','vector_direction_of_unit_cut'}))
            error('VSkel:firstOutwardCut:badSkeleton', ['vertexSkeleton must be a structure with a polytope field whose first ' ...
                'depth has the fields Vertices, Faces and vector_direction_of_unit_cut, as given by fcn_VSkel_polytopeFindVertexSkeleton.']);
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

% Two kinds of event are looked for, both exact, since every corner and
% every wall line moves in a straight line as the cut changes. The first
% outward event is the one closest to 0.
%  1. A wall shrinks to zero length. For the wall from corner a to corner b,
%     at a cut c its two ends are at Va + c*Da and Vb + c*Db. Its length
%     along its own direction u is then L + c*rate, with rate = (Db - Da).u.
%     For c below 0 the wall gets shorter only if rate > 0, and reaches zero
%     length at c = -L/rate.
%  2. A corner of the same piece reaches a wall that is not one of its own
%     two (two parts of the outline growing into each other, B036). With n
%     the wall's inward unit normal, the wall's line at a cut c is
%     n.x = n.Va + c, so a corner V moving with direction D reaches it at
%     c = -n.(V - Va)/(n.D - 1). It counts if the corner is then on the
%     wall, the wall's ends included (two corners meeting head-on).
firstOutwardCut = -Inf;
for ith_polytope = 1:numel(vertexSkeleton(1).polytope)
    thisPiece = vertexSkeleton(1).polytope(ith_polytope);
    corners = thisPiece.Vertices;
    directions = thisPiece.vector_direction_of_unit_cut;
    startTolerance = 1E-12*max([1; abs(corners(:))]);
    for ith_face = 1:size(thisPiece.Faces,1)
        startCorner = thisPiece.Faces(ith_face,1);
        endCorner = thisPiece.Faces(ith_face,2);
        wallVector = corners(endCorner,:) - corners(startCorner,:);
        wallLength = norm(wallVector);
        if wallLength==0
            continue
        end
        unitAlongWall = wallVector/wallLength;

        % 1. The wall shrinking to zero length
        rate = dot(directions(endCorner,:) - directions(startCorner,:), unitAlongWall);
        if rate > 1E-12
            firstOutwardCut = max(firstOutwardCut, -wallLength/rate);
        end

        % 2. Another corner reaching this wall. The wall's own corners move
        % inward at speed 1 along its inward normal (n.D = 1), which gives
        % the normal's sign whichever way the loop runs
        inwardNormal = [-unitAlongWall(2) unitAlongWall(1)];
        if dot(inwardNormal, directions(startCorner,:)) < 0
            inwardNormal = -inwardNormal;
        end
        approachRates = directions*inwardNormal' - 1;
        hitCuts = -((corners - corners(startCorner,:))*inwardNormal')./approachRates;
        flagPossible = abs(approachRates) >= 1E-12 & hitCuts < -startTolerance & hitCuts > firstOutwardCut;
        flagPossible([startCorner endCorner]) = false;
        for jth_corner = find(flagPossible)'
            hitCut = hitCuts(jth_corner);
            if hitCut <= firstOutwardCut
                continue   % an event closer to 0 was found meanwhile
            end
            % Is the corner between the wall's two ends at that cut? (If the
            % wall has already shrunk away, event 1 comes first)
            endA = corners(startCorner,:) + directions(startCorner,:)*hitCut;
            endB = corners(endCorner,:) + directions(endCorner,:)*hitCut;
            cornerThen = corners(jth_corner,:) + directions(jth_corner,:)*hitCut;
            wallThen = endB - endA;
            if dot(wallThen, wallVector) <= 0
                continue
            end
            alongWall = dot(cornerThen - endA, wallThen)/dot(wallThen, wallThen);
            if alongWall > -1E-9 && alongWall < 1 + 1E-9
                firstOutwardCut = hitCut;
            end
        end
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
    fcn_INTERNAL_plotOutward(figNum, vertexSkeleton, firstOutwardCut);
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

%% fcn_INTERNAL_plotOutward
function fcn_INTERNAL_plotOutward(figNum, vertexSkeleton, firstOutwardCut)
% The original shape in black, and its outline grown to the first outward
% event dashed (or, for a shape with none, grown by a tenth of its size,
% to show the rule still holds)
figHandle = figure(figNum);
axesHandle = get(figHandle,'CurrentAxes');
if isempty(axesHandle)
    axesHandle = axes('Parent',figHandle);
end
hold(axesHandle,'on');
grid(axesHandle,'on');
axis(axesHandle,'equal');
allVertices = vertcat(vertexSkeleton(1).polytope.Vertices);
if isinf(firstOutwardCut)
    shownCut = -0.1*max(max(allVertices,[],1) - min(allVertices,[],1));
    shownName = sprintf('Grown by %.3g (no outward event)', -shownCut);
else
    shownCut = firstOutwardCut;
    shownName = sprintf('At the first outward event, cut %.3g', firstOutwardCut);
end
for ith_polytope = 1:numel(vertexSkeleton(1).polytope)
    thisPiece = vertexSkeleton(1).polytope(ith_polytope);
    originalLoops = fcn_VSkel_polytopeLoopsFromFaces(thisPiece.Vertices, thisPiece.Faces, FigNum=-1);
    grownLoops = fcn_VSkel_polytopeLoopsFromFaces(thisPiece.Vertices + shownCut*thisPiece.vector_direction_of_unit_cut, thisPiece.Faces, FigNum=-1);
    for ith_loop = 1:numel(originalLoops)
        plot(axesHandle, originalLoops{ith_loop}(:,1), originalLoops{ith_loop}(:,2), 'k-', 'LineWidth', 2, 'DisplayName', 'Original shape');
        plot(axesHandle, grownLoops{ith_loop}(:,1), grownLoops{ith_loop}(:,2), '--', 'Color', [0.85 0 0], 'LineWidth', 1.5, 'DisplayName', shownName);
    end
end
xlabel(axesHandle,'X [m]');
ylabel(axesHandle,'Y [m]');
end % Ends fcn_INTERNAL_plotOutward
