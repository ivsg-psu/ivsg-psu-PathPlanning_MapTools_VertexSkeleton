function firstOutwardCut = fcn_VSkel_polytopeFirstOutwardCut(vertexSkeleton, options)
% fcn_VSkel_polytopeFirstOutwardCut
% Finds how far a shape can be grown outward by the simple rule for a
% negative cut before that rule stops being exact. For a cut c below 0,
% the plotting tools move each original corner by c times its unit-cut
% vector (vertexSkeleton(1).polytope(k).vector_direction_of_unit_cut),
% which moves every wall outward by exactly -c (the mitered outward
% offset). The outline would start to cross itself at the first of two
% kinds of event, and that cut, the first outward event, is returned:
%   1. a wall shrinks to zero length (on a shape with inward corners, the
%      walls beside a notch get shorter as the shape grows);
%   2. a corner reaches a wall of its own piece that is not one of its two
%      walls, the wall's ends included: two parts of the outline growing
%      into each other, for example the feet of two legs meeting head-on
%      (B036, found 2026-12-17; before, only event 1 was looked for).
% A shape with neither (a convex shape) has none (-Inf). Every corner and
% every wall line moves in a straight line as the cut changes, so both
% events are exact and quick to find.
%
% The same rule serves any stretch of a skeleton, not only the original
% shape: with the Outline, Directions and StartCut options, it works on
% an outline as fcn_VSkel_storeSkeleton stores it (fcn_VSkel_shapeAtExpansion
% uses this for skeletons pruned by depth).
%
% FORMAT:
%
%       firstOutwardCut = fcn_VSkel_polytopeFirstOutwardCut(vertexSkeleton, ...
%           (Outline=outline), (Directions=directions), (StartCut=startCut), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      input.
%
% INPUTS:
%
%      vertexSkeleton: the skeleton structure, as given by
%      fcn_VSkel_polytopeFindVertexSkeleton. Only its first depth (the
%      original shape) is used: vertexSkeleton(1).polytope(k) with the
%      fields Vertices, Faces and vector_direction_of_unit_cut. May be []
%      when Outline is given.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      Outline: instead of the skeleton's first depth, an outline: a
%      P-by-2 matrix of closed loops (first point repeated at the end)
%      with a NaN row after each loop, as fcn_VSkel_storeSkeleton stores
%      each stretch (its Base). Each loop is checked on its own (separate
%      loops growing into each other are pieces overlapping, not counted).
%      Default [] (use the skeleton).
%
%      Directions: with Outline, the direction of travel of each of its
%      points for a cut of 1 (the stored Direction), the same size.
%
%      StartCut: with Outline, the cut at which the outline is given; the
%      answer is then a cut below StartCut. Default 0.
%
%      FigNum: a figure number to plot the original shape (black) and its
%      outline at the first outward event (dashed). If empty (the
%      default), no plot is made (nor is one made with Outline). If set to
%      -1, skips any input checking or debugging, and makes no plot.
%
% OUTPUTS:
%
%      firstOutwardCut: the cut (below 0, or below StartCut) at which the
%      outline grown outward would first start to cross itself; -Inf if it
%      never does (a convex shape).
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
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - also finds a corner reaching a wall of its own piece (B036, Q176 A),
%   % moved here from fcn_VSkel_shapeAtExpansion so both use one rule;
%   % options Outline, Directions, StartCut for any stored stretch
%   % (VertexSkeleton card #2)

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
    options.Outline = []      % An outline as stored (closed loops, NaN rows); [] to use the skeleton
    options.Directions = []   % With Outline: each point's direction for a cut of 1
    options.StartCut = 0      % With Outline: the cut at which it is given
    options.FigNum = []       % Figure to plot in; [] for no plot, -1 for fast mode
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

        if isempty(options.Outline)
            % Check the vertexSkeleton input: a structure whose first depth has
            % the three fields
            if ~isstruct(vertexSkeleton) || ~isfield(vertexSkeleton,'polytope') || isempty(vertexSkeleton) ...
                    || ~all(isfield(vertexSkeleton(1).polytope,{'Vertices','Faces','vector_direction_of_unit_cut'}))
                error('VSkel:firstOutwardCut:badSkeleton', ['vertexSkeleton must be a structure with a polytope field whose first ' ...
                    'depth has the fields Vertices, Faces and vector_direction_of_unit_cut, as given by fcn_VSkel_polytopeFindVertexSkeleton.']);
            end
        else
            % Check the Outline, Directions and StartCut options
            if ~isnumeric(options.Outline) || size(options.Outline,2)~=2 || ~isequal(size(options.Directions), size(options.Outline))
                error('VSkel:firstOutwardCut:badOutline', ['The Outline option must be a P-by-2 matrix of closed loops with NaN rows, ' ...
                    'and Directions a matrix of the same size, as fcn_VSkel_storeSkeleton stores them.']);
            end
            if ~isnumeric(options.StartCut) || ~isscalar(options.StartCut)
                error('VSkel:firstOutwardCut:badStartCut', 'The StartCut option must be one number.');
            end
        end
    end
end

% Does user want to show the plots? (Not for an Outline: there is no
% skeleton to draw)
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed) && isempty(options.Outline)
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

% The outline to check, as groups of corners (Vertices), their directions
% for a cut of 1, and walls (Faces: rows of two corner numbers): one group
% per piece of the skeleton's first depth, or one per loop of an Outline
groups = struct('Vertices', {}, 'Directions', {}, 'Faces', {});
if isempty(options.Outline)
    startCut = 0;
    for ith_polytope = 1:numel(vertexSkeleton(1).polytope)
        thisPiece = vertexSkeleton(1).polytope(ith_polytope);
        groups(end+1) = struct('Vertices', thisPiece.Vertices, 'Directions', thisPiece.vector_direction_of_unit_cut, ...
            'Faces', thisPiece.Faces); %#ok<AGROW>
    end
else
    startCut = options.StartCut;
    loopBreaks = [0; find(isnan(options.Outline(:,1))); size(options.Outline,1)+1];
    for ith_loop = 1:numel(loopBreaks)-1
        loopRows = loopBreaks(ith_loop)+1:loopBreaks(ith_loop+1)-1;
        Ncorners = numel(loopRows) - 1;   % each loop is closed: its first point repeated at its end
        if Ncorners < 3
            continue
        end
        loopRows = loopRows(1:Ncorners);
        groups(end+1) = struct('Vertices', options.Outline(loopRows,:), 'Directions', options.Directions(loopRows,:), ...
            'Faces', [(1:Ncorners)' [2:Ncorners 1]']); %#ok<AGROW>
    end
end

firstOutwardCut = -Inf;
for ith_group = 1:numel(groups)
    firstOutwardCut = max(firstOutwardCut, fcn_INTERNAL_firstEventOfGroup(groups(ith_group), startCut));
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

%% fcn_INTERNAL_firstEventOfGroup
function firstEventCut = fcn_INTERNAL_firstEventOfGroup(group, startCut)
% The first outward event of one group of corners and walls, below
% startCut; -Inf if none. Corners move as V + D*(cut - startCut).
%  1. A wall from corner a to corner b keeps its direction u, so its
%     length is L + (cut - startCut)*rate, with rate = (Db - Da).u; going
%     outward (cut decreasing) it shrinks only if rate > 0, and reaches
%     zero length at cut = startCut - L/rate.
%  2. A corner v0 moving with direction dv reaches the line of a wall that
%     is not one of its own two walls, n.x = n.p0 + (cut - startCut) (n the
%     wall's inward unit normal: its own corners move along it at speed 1),
%     at cut = startCut - n.(v0 - p0)/(n.dv - 1); counted if the corner then
%     lies on the wall, its ends included (two corners meeting head-on).
firstEventCut = -Inf;
startTolerance = 1E-12*max(1, max(abs(group.Vertices(:))));
Ncorners = size(group.Vertices,1);
for ith_face = 1:size(group.Faces,1)
    cornerA = group.Faces(ith_face,1);
    cornerB = group.Faces(ith_face,2);
    wallStart = group.Vertices(cornerA,:);
    wallVector = group.Vertices(cornerB,:) - wallStart;
    wallLengthSquared = wallVector*wallVector';
    if wallLengthSquared == 0
        continue
    end
    wallLength = sqrt(wallLengthSquared);

    % 1. The wall shrinking to zero length
    rate = (group.Directions(cornerB,:) - group.Directions(cornerA,:))*wallVector'/wallLength;
    if rate > 1E-12
        firstEventCut = max(firstEventCut, startCut - wallLength/rate);
    end

    % 2. Another corner reaching this wall
    inwardNormal = [-wallVector(2) wallVector(1)]/wallLength;
    if inwardNormal*group.Directions(cornerA,:)' < 0
        inwardNormal = -inwardNormal;
    end
    for ith_corner = setdiff(1:Ncorners, [cornerA cornerB])
        cornerStart = group.Vertices(ith_corner,:);
        cornerDirection = group.Directions(ith_corner,:);
        approachRate = inwardNormal*cornerDirection' - 1;
        if abs(approachRate) < 1E-12
            continue
        end
        hitCut = startCut - (inwardNormal*(cornerStart - wallStart)')/approachRate;
        if hitCut >= startCut - startTolerance || hitCut <= firstEventCut
            continue
        end
        % Is the corner on the wall at that cut (the wall not yet shrunk away)?
        moveBy = hitCut - startCut;
        endA = wallStart + group.Directions(cornerA,:)*moveBy;
        endB = group.Vertices(cornerB,:) + group.Directions(cornerB,:)*moveBy;
        wallThen = endB - endA;
        wallThenSquared = wallThen*wallThen';
        if wallThenSquared == 0 || wallThen*wallVector' <= 0
            continue
        end
        alongWall = ((cornerStart + cornerDirection*moveBy - endA)*wallThen')/wallThenSquared;
        if alongWall > -1E-9 && alongWall < 1 + 1E-9
            firstEventCut = hitCut;
        end
    end
end
end % Ends fcn_INTERNAL_firstEventOfGroup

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
