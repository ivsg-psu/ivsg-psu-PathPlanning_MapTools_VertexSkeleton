function [vertices, shapeInfo] = fcn_VSkel_loadTestShape(shapeName, options)
% fcn_VSkel_loadTestShape
% Gives a test shape by name: a named shape built on purpose to cause one
% kind of vertex skeleton event (an edge vanishing, a split, two tips
% meeting, a hole joining the outline...), or a random shape made from a
% seed so that a failure can be repeated. All the named shapes, with what
% each is for, are in ONE list (the EDIT HERE block in the internal
% function fcn_INTERNAL_shapeList at the end of this file), so a shape that
% once broke the code is kept and can be used by every test script.
%
% FORMAT:
%
%       [vertices, shapeInfo] = fcn_VSkel_loadTestShape(shapeName, (Seed=seed), (NumRooms=numRooms), (FigNum=figNum))
%
%       [shapeNames, shapeInfo] = fcn_VSkel_loadTestShape('list')
%
%      Optional inputs are given as Name=Value pairs after the required
%      input, in any order. Any option not given takes its default.
%
% INPUTS:
%
%      shapeName: the name of the shape, as text, for example 'ring' or
%      'random star'. Upper and lower case are treated alike. The word
%      'list' gives the names of all the shapes instead of one shape.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      Seed: for the random shapes ('random convex', 'random right-angled',
%      'random star', 'random with holes', 'random bush', 'rooms and
%      hallways'), the seed of the
%      random numbers.
%      The same seed always gives the same shape. Default is 1. The other
%      shapes ignore it. The random numbers come from a separate random
%      stream, so MATLAB's own random numbers (rng) are not changed.
%
%      NumRooms: for 'rooms and hallways' only, how many main rooms the map
%      has: a whole number, 1 or more. Default is 6. The first rooms of a
%      long map are the same as those of a short one with the same seed.
%
%      FigNum: a figure number to plot the shape in: outer loops in blue,
%      holes in red, with the name as the title. If empty (the default),
%      nothing is plotted. If set to -1, skips any input checking or
%      debugging, and nothing is plotted.
%
% OUTPUTS:
%
%      vertices: a 1 x L cell array of the shape's loops. Each loop is an
%      N x 2 matrix of [x y] points, closed: the first row is repeated at
%      the end. Outer loops run counter-clockwise and holes run clockwise
%      (VertexSkeleton D015). A shape with one loop is still a 1 x 1 cell.
%      A single point is the loop [x y; x y]; a single line is [a; b; a].
%      For 'list': an M x 1 cell array of the names of all the shapes.
%
%      shapeInfo: a structure that describes the shape, with the fields
%
%        Name             - the shape's name, as in the list
%        Description      - what the shape is, what happens as it shrinks,
%                           and how the expected cut distances were worked
%                           out by hand
%        Event            - the kinds of skeleton event it causes, as the
%                           numbers 1 to 11 of the catalogue in section 8
%                           of Documents/Documentation_VertexSkeleton_holes.md
%                           (the main one first):
%                            1 an edge collapses (corners merge)
%                            2 parallel walls meet (a part becomes a line)
%                            3 a sharp inward tip lands on a wall (split)
%                            4 two inward tips meet, vertex on vertex
%                            5 a tip lands on the end of a wall just as
%                              that wall vanishes
%                            6 several splits at the same cut
%                            7 two vertices land on one spot of a wall, or
%                              a vertex sits in the middle of a wall
%                            8 separate pieces finish at the same cut
%                            9 events very close together, or equal only
%                              to rounding
%                           10 degenerate inputs
%                           11 holes (joins, and the clean-up of section 7)
%        CodeReached      - which function, and which part of it, the shape
%                           is meant to exercise, in words
%        ExpectedCuts     - an M x 1 column of the cut distances where the
%                           skeleton changes, starting at 0, worked out by
%                           hand; [] if not known
%        ExpectedFirstCut - the first cut distance after 0, worked out by
%                           hand; [] if not known. When ExpectedCuts is
%                           known, this is ExpectedCuts(2).
%        HasHoles         - true if the shape has a hole (a clockwise loop
%                           given on purpose as a hole)
%        IsCleanupCase    - true for the wrong-hole cases of section 7 of
%                           the design (a hole that crosses or touches the
%                           outline, lies outside it, or overlaps another
%                           hole), which the clean-up must fix first
%        BreaksDirectionRule - true if a loop is given the wrong way round
%                           on purpose (for example an outer loop given
%                           clockwise), to test how the code deals with it
%
%      For 'list': an M x 1 structure array with these fields for every
%      shape, in the order of the names.
%
%      Hand-worked cut distances follow the library's own rule for
%      parallel walls (BUG case 90001 of script_test_fcn_VSkel_polytopeFindVertexSkeleton):
%      a part squeezed to zero width stays as a line segment, whose two
%      ends then move toward each other at speed 1, so a line of length L
%      left at cut c finishes at cut c + L/2. They also count, as an
%      event, a corner reaching a vertex that sits in the middle of a wall
%      (for example where a line broke off): the paths of two vertices
%      merge there, even though the outline does not change.
%
% DEPENDENCIES:
%
%      (none outside base MATLAB)
%
% EXAMPLES:
%
%       % The ring of the holes design, plotted in figure 1
%       vertices = fcn_VSkel_loadTestShape('ring', FigNum=1);
%
%       % A random star; the same seed gives the same star every time
%       vertices = fcn_VSkel_loadTestShape('random star', Seed=7);
%
%       % The names of all the shapes, and what each is for
%       [shapeNames, shapeInfo] = fcn_VSkel_loadTestShape('list');
%
%       See the script:
%       script_test_fcn_VSkel_loadTestShape for a full test suite.
%
% This function was written on 2026_12_13 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - wrote the code: named shapes for each event of the catalogue in
%   % section 8 of the holes design, the five clean-up cases of its
%   % section 7, three "showcase" shapes for demos, and four kinds of
%   % random shape (VertexSkeleton W010, D017, D018)
% - 'three in a line' and 'two rooms, 1e-9 apart' expect the cuts that
%   % follow Sean's D021 (vertices on a straight wall removed; events
%   % closer than 1e-10 times the shape size are one event)
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - two walkway shapes for the walkway demo's three cases (W022):
%   % 'warehouse with perimeter pillars' (loop only) and 'showcase floor
%   % plan with loop' (loop and branch)
% - 'single bush': a real bush outline traced from a photo and smoothed,
%   % for the timing demo (W025, Q064 A)
% - 'random bush': a seeded lobed bush for the timing demo's field (W025,
%   % Q057 A3)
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
% - five shapes drawn by Claude (pedestrian, horse, tree, cyclist, dog),
%   % moved here from the research studies for the fields tests and demo
%   % (VertexSkeleton card #1, Q173, D069)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - 'rooms and hallways': a long generated map of rooms and hallways, like
%   % a Dungeons and Dragons map, with the new option NumRooms
%   % (VertexSkeleton W062, Q209 A)

% TO-DO:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu
% - add each shape that breaks the code to the EDIT HERE list, with the
%   % event it causes
% - 2D only; 3D shapes to be added when the 3D work starts
% - Not run by any test (coverage 2026-12-15, W014): lines 198-200, 348 (debug printing), 808-818 (argument defaults every list entry overrides), 929, 956, 965 (safety branches no listed shape reaches); left as they are


% Declare the inputs. This block only names the inputs and sets the
% option defaults: it has no class, size, or validator checks, so it
% adds little time to each call. The real input checks are in the
% gated section below, which can be skipped with FigNum=-1 or with
% the MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS environment variable.
arguments
    shapeName
    options.Seed = 1      % Seed of the random numbers, for random shapes
    options.NumRooms = 6  % Main rooms of the 'rooms and hallways' map
    options.FigNum = []   % Figure to plot in; [] for none, -1 for fast mode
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

        % Check the shapeName input: one piece of text
        if ~((ischar(shapeName) && (isrow(shapeName) || isempty(shapeName))) || (isstring(shapeName) && isscalar(shapeName)))
            error('VSkel:loadTestShape:badName','The shapeName input must be text, for example ''ring''. Use ''list'' to get all the names.');
        end

        % Check the Seed option: one whole number, 0 or more
        if ~isnumeric(options.Seed) || ~isscalar(options.Seed) || ~isfinite(options.Seed) || options.Seed<0 || options.Seed~=round(options.Seed)
            error('VSkel:loadTestShape:badSeed','The Seed option must be one whole number, 0 or more.');
        end

        % Check the NumRooms option: one whole number, 1 or more
        if ~isnumeric(options.NumRooms) || ~isscalar(options.NumRooms) || ~isfinite(options.NumRooms) || options.NumRooms<1 || options.NumRooms~=round(options.NumRooms)
            error('VSkel:loadTestShape:badNumRooms','The NumRooms option must be one whole number, 1 or more.');
        end

        % Check the FigNum option: empty, or one positive whole number
        if ~isempty(options.FigNum) && (~isnumeric(options.FigNum) || ~isscalar(options.FigNum) || options.FigNum<1 || options.FigNum~=round(options.FigNum))
            error('VSkel:loadTestShape:badFigNum','The FigNum option must be empty, -1, or a positive whole number.');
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

% All the shapes, from the one EDIT HERE list
allShapes = fcn_INTERNAL_shapeList;
allNames  = {allShapes.Name}';
infoFields = {'Name','Description','Event','CodeReached','ExpectedCuts','ExpectedFirstCut','HasHoles','IsCleanupCase','BreaksDirectionRule'};

thisName = char(shapeName);
if strcmpi(thisName,'list')
    % The list of names, and the information about every shape
    vertices  = allNames;
    shapeInfo = rmfield(allShapes, setdiff(fieldnames(allShapes), infoFields));
    shapeInfo = orderfields(shapeInfo, infoFields);
    shapeInfo = shapeInfo(:);
    flag_do_plots = 0; % There is no single shape to plot
else
    % Find the shape by its name
    shapeIndex = find(strcmpi(allNames, thisName), 1);
    if isempty(shapeIndex)
        error('VSkel:loadTestShape:unknownName', ...
            'There is no test shape named "%s". Use fcn_VSkel_loadTestShape(''list'') to get all the names.', thisName);
    end
    thisShape = allShapes(shapeIndex);

    % Its loops: a random shape is made from the seed; a named shape is
    % taken from the list and each loop closed (the list writes them open)
    if ~isempty(thisShape.RandomKind)
        randomStream = RandStream('mt19937ar','Seed',options.Seed);
        vertices = fcn_INTERNAL_makeRandomShape(thisShape.RandomKind, randomStream, options.NumRooms);
    else
        vertices = cell(1,length(thisShape.Loops));
        for ith_loop = 1:length(thisShape.Loops)
            openLoop = thisShape.Loops{ith_loop};
            vertices{ith_loop} = [openLoop; openLoop(1,:)];
        end
    end

    % Its information
    shapeInfo = rmfield(thisShape, setdiff(fieldnames(thisShape), infoFields));
    shapeInfo = orderfields(shapeInfo, infoFields);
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
    clf(figHandle);
    axesHandle = axes(figHandle);
    hold(axesHandle,'on');
    grid(axesHandle,'on');
    axis(axesHandle,'equal');

    % Outer loops in blue, holes in red. A loop is drawn as a hole if it
    % runs clockwise and is not the first loop (a clockwise first loop is
    % a wrongly given outer loop, as in the shape 'clockwise input').
    outerColor = [0 0.25 0.6];
    holeColor  = [0.8 0.2 0.1];
    outerHandle = [];
    holeHandle  = [];
    for ith_loop = 1:length(vertices)
        thisLoop = vertices{ith_loop};
        isHole = ith_loop>1 && fcn_INTERNAL_signedArea(thisLoop)<0;
        if isHole
            holeHandle = plot(axesHandle,thisLoop(:,1),thisLoop(:,2),'.-','Color',holeColor,'LineWidth',2,'MarkerSize',14);
        else
            outerHandle = plot(axesHandle,thisLoop(:,1),thisLoop(:,2),'.-','Color',outerColor,'LineWidth',2,'MarkerSize',14);
        end
    end

    % A legend with one entry for each kind of loop drawn
    legendHandles = [outerHandle holeHandle];
    legendNames = {'outer loop','hole'};
    legendNames = legendNames([~isempty(outerHandle) ~isempty(holeHandle)]);
    legend(axesHandle,legendHandles,legendNames,'Location','best');

    title(axesHandle,shapeInfo.Name,'Interpreter','none');
    xlabel(axesHandle,'x');
    ylabel(axesHandle,'y');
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

%% fcn_INTERNAL_shapeList
function allShapes = fcn_INTERNAL_shapeList
% Every test shape, with what it is for. This is the ONE list of test
% shapes: add new shapes here, nowhere else.
%
% Loops are written OPEN here (the first row is NOT repeated at the end);
% the main function closes them. Outer loops counter-clockwise, holes
% clockwise. Each shape gives its Name, Loops (or RandomKind for a random
% shape), Event, ExpectedCuts or ExpectedFirstCut where they were worked
% out by hand, the flags, a Description and CodeReached.

% Shapes used by several entries
twoRooms = [0 0; 4 0; 4 1.5; 8 1.5; 8 0; 12 0; 12 4; 8 4; 8 2.5; 4 2.5; 4 4; 0 4];
squareOneCornerCut = [0 0; 10 0; 10 8.5; 8 10; 0 10];
lineRule = ' (The line follows the library''s rule for parallel walls: it stays as a line segment whose ends move toward each other at speed 1, BUG case 90001.)';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% EDIT HERE: the list of test shapes
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
s = fcn_INTERNAL_entry(Name='square', ...
    Loops={[0 0; 10 0; 10 10; 0 10]}, Event=1, ExpectedCuts=[0; 5], ...
    Description='A 10 x 10 square. All four corners move along the diagonals and meet at the center (5,5) at cut 5, the half-width.', ...
    CodeReached='fcn_VSkel_polytopeFindMaxEdgeCut with all edge cuts equal; the end of the skeleton when one loop shrinks to one point.');

s(end+1) = fcn_INTERNAL_entry(Name='regular hexagon', ...
    Loops={[2 0; 1 sqrt(3); -1 sqrt(3); -2 0; -1 -sqrt(3); 1 -sqrt(3)]}, Event=[1 9], ExpectedCuts=[0; sqrt(3)], ...
    Description='A regular hexagon with corners 2 from the center. All six corners reach the center at once, at the inradius 2*cos(30 deg) = sqrt(3). The corners hold sqrt(3), so the six edge cuts are equal only to rounding.', ...
    CodeReached='fcn_VSkel_polytopeFindMaxEdgeCut: six equal edge cuts that differ by rounding must be treated as one event.');

s(end+1) = fcn_INTERNAL_entry(Name='square, one corner cut', ...
    Loops={squareOneCornerCut}, Event=1, ExpectedCuts=[0; 3; 5], ...
    Description=['A 10 x 10 square with its top-right corner cut off by the edge from (10,8.5) to (8,10), on the line 3x + 4y = 64. ' ...
    'That edge vanishes first: its ends meet at the point (7,7), which is 3 from the right wall, the top wall and the cut edge ((64 - 21 - 28)/5 = 3), so at cut 3. ' ...
    'What is left is the square from 3 to 7, which shrinks to its center at cut 5.'], ...
    CodeReached='fcn_VSkel_polytopeFindMaxEdgeCut (one edge vanishes before the others) and the merging of its two ends in fcn_VSkel_polytopeMergeIntersectingVertices.');

s(end+1) = fcn_INTERNAL_entry(Name='goofy polytope', ...
    Loops={[0 0; 10 0; 5 15; 4 17; 1 13; 0 5]}, Event=1, ...
    Description='A convex six-sided shape with edges of very different lengths (TEST case 20008 of the skeleton''s test script). It loses one corner at a time: 6 corners, then 5, 4, 3, then a point. Cuts not worked out by hand.', ...
    CodeReached='fcn_VSkel_polytopeFindMaxEdgeCut and the corner merging, once per event, for a convex shape.');

s(end+1) = fcn_INTERNAL_entry(Name='rectangle', ...
    Loops={[0 0; 10 0; 10 5; 0 5]}, Event=2, ExpectedCuts=[0; 2.5; 5], ...
    Description=['A 10 x 5 rectangle. The long walls meet at cut 2.5, leaving the line from (2.5,2.5) to (7.5,2.5), of length 5, which finishes at 2.5 + 5/2 = 5.' lineRule], ...
    CodeReached='The parallel-wall rule of fcn_VSkel_polytopeFindVertexSkeleton: a loop becomes a line segment (a 3-row loop).');

s(end+1) = fcn_INTERNAL_entry(Name='two rooms', ...
    Loops={twoRooms}, Event=[2 6 8], ExpectedCuts=[0; 0.5; 2; 3], ...
    Description=['Two 4 x 4 rooms joined by a neck 1 wide (BUG case 90001, the "dumbbell"). The neck closes at 0.5, splitting the shape at both ends of the neck at once; ' ...
    'the rooms, now 3 x 3, finish together at 2; the neck is left as the line from (3.5,2) to (8.5,2), of length 5, which finishes at 0.5 + 5/2 = 3.' lineRule], ...
    CodeReached='The B009 walk of fcn_VSkel_polytopeMergeIntersectingVertices (several splits at one cut), the parallel-wall rule, and two pieces finishing at one cut (B013).');

s(end+1) = fcn_INTERNAL_entry(Name='two rooms, start at neck', ...
    Loops={circshift(twoRooms,-2,1)}, Event=[2 6 8], ExpectedCuts=[0; 0.5; 2; 3], ...
    Description='The same two rooms as ''two rooms'', but the list of corners starts at a corner of the neck. The cuts must not change: 0.5, 2, 3.', ...
    CodeReached='The B009 walk of fcn_VSkel_polytopeMergeIntersectingVertices when the walk starts at a vertex that is merged.');

s(end+1) = fcn_INTERNAL_entry(Name='one tip', ...
    Loops={[0 0; 3 0; 5 5; 7 0; 10 0; 5 10; 0 5]}, Event=3, ...
    Description='A shape with one sharp inward tip at (5,5) that moves up and lands on the upper walls, splitting the shape (TEST case 20010 of the skeleton''s test script). Cuts not worked out by hand.', ...
    CodeReached='fcn_VSkel_polytopeFindEnclosedSpheres and fcn_VSkel_polytopeFindMinimumEnclosedSphere (a vertex reaching a wall), then the split in fcn_VSkel_polytopeMergeIntersectingVertices.');

s(end+1) = fcn_INTERNAL_entry(Name='tip lands on a wall', ...
    Loops={[0 0; 4 0; 5 3; 6 0; 10 0; 10 4; 0 4]}, Event=3, ExpectedCuts=[0; 1/(1+sqrt(10)); 2; 2+(4-sqrt(10))/3], ...
    Description=['A 10 x 4 rectangle with a V-shaped notch from below, tip at (5,3), sides of slope 3. ' ...
    'The tip moves straight up at speed sqrt(10) (its distance to a side, 3x - y = 12, grows as 1/sqrt(10) of its rise); the top wall moves down at speed 1; they meet when 3 + sqrt(10)*c = 4 - c, at c = 1/(1 + sqrt(10)) = 0.2403: the split. ' ...
    'Each half is then a four-sided shape between walls 4 apart; its top, bottom and outer walls meet at c = 2, leaving a line from x = 2 to x = (14 - 2*sqrt(10))/3, of length (8 - 2*sqrt(10))/3, which finishes at 2 + (4 - sqrt(10))/3 = 2.2792. The two halves are mirror images, so their events are equal only to rounding.' lineRule], ...
    CodeReached='fcn_VSkel_polytopeFindEnclosedSpheres and fcn_VSkel_polytopeFindMinimumEnclosedSphere (a tip reaching a wall before any edge vanishes), then the split in fcn_VSkel_polytopeMergeIntersectingVertices.');

s(end+1) = fcn_INTERNAL_entry(Name='hard non-convex', ...
    Loops={[0 0; 5 0; 6 4; 7 0; 10 0; 10 10; 4 10; 4 5; 0 5]}, Event=[3 1], ...
    Description='A tip from below and an inward right-angled corner at (4,5), with a vertical wall (TEST case 20011 of the skeleton''s test script). Cuts not worked out by hand.', ...
    CodeReached='fcn_VSkel_polytopeFindEnclosedSpheres with a sharp tip and a right-angled inward corner in one shape.');

s(end+1) = fcn_INTERNAL_entry(Name='tip on wall, straight right wall', ...
    Loops={[5 4; 6 0; 10 0; 10 7; 8 8; 10 9; 10 15; 0 15; 0 0; 4 0]}, Event=3, ...
    Description='A tip from below at (5,4) and a tip from the right at (8,8) (TEST case 20013 of the skeleton''s test script). A sharp tip hits a wall here, where MATLAB''s polybuffer lets the tip pass through, so the areas differ from polybuffer on purpose. Cuts not worked out by hand.', ...
    CodeReached='fcn_VSkel_polytopeFindMinimumEnclosedSphere: which of two tips reaches a wall first; the split that follows.');

s(end+1) = fcn_INTERNAL_entry(Name='tip on wall, slanted top corner', ...
    Loops={[5 4; 6 0; 10 0; 10 7; 8 8; 10 9; 15 15; 0 15; 0 0; 4 0]}, Event=3, ...
    Description='As ''tip on wall, straight right wall'', but the top-right corner is pulled out to (15,15), so the right wall is slanted above the tip (TEST case 20014 of the skeleton''s test script). Cuts not worked out by hand.', ...
    CodeReached='fcn_VSkel_polytopeFindMinimumEnclosedSphere with a tip landing on a slanted wall.');

s(end+1) = fcn_INTERNAL_entry(Name='two tips that meet', ...
    Loops={[5 4; 6 0; 10 0; 10 10; 6 10; 5 6; 4 10; 0 10; 0 0; 4 0]}, Event=[4 3], ExpectedCuts=[0; 1/sqrt(17); 16/(3+sqrt(17)); 21/(4+sqrt(17))], ...
    Description=['A 10 x 10 square with a notch from below (tip (5,4)) and one from above (tip (5,6)), sides of slope 4 (TEST case 20012 of the skeleton''s test script). ' ...
    'Each tip moves toward the other at speed sqrt(17); they meet at (5,5) when 2*sqrt(17)*c = 2, at c = 1/sqrt(17) = 0.2425: vertex on vertex, splitting the shape into two mirror halves. ' ...
    'In each half, the bottom and top walls vanish when the corner (c,c) meets the notch side 4x - y - 16 = -sqrt(17)*c, at c = 16/(3 + sqrt(17)) = 2.2462; ' ...
    'the triangle left (outer wall and the two notch sides) shrinks to its incenter (21/(4 + sqrt(17)), 5) at c = 21/(4 + sqrt(17)) = 2.5852.'], ...
    CodeReached='fcn_VSkel_polytopeMergeIntersectingVertices: two moving vertices reaching the same point (vertex-to-vertex contact), then a split.');

s(end+1) = fcn_INTERNAL_entry(Name='tip lands on a vanishing wall', ...
    Loops={[0 0; 5.5 0; 7 2; 8.5 0; 10 0; 10 8.5; 8 10; 0 10]}, Event=[5 1 4], ExpectedCuts=[0; 1; 3; 11/3; 13/3], ...
    Description=['The square of ''square, one corner cut'' with a notch from below, tip (7,2), sides 4x - 3y = 22 and 4x + 3y = 34 (slopes 4/3). ' ...
    'At cut 1 the short bottom edge from (8.5,0) to (10,0) vanishes at (9,1) (the point 1 from the bottom wall, the right wall and the notch side: (40 - 4c + 3c - 34)/5 = c). ' ...
    'The tip moves up at speed 5/3 and reaches (7,7) at cut 3; at that same cut the cut corner edge vanishes at (7,7) (see ''square, one corner cut''), and so does what is left of the right wall: the tip lands exactly on the end of the top wall as the walls beside it vanish. ' ...
    'The part right of the tip ends at that point. The part left of it, (3,3), (4,3), (7,7), (3,7), loses its bottom edge (length 5.5 - 1.5c) at c = 11/3, and the triangle left shrinks to the point (13/3, 17/3) at c = 13/3 (it is 13/3 from the left wall, the top wall and the line 4x - 3y = 22).'], ...
    CodeReached='The tie between an edge vanishing (fcn_VSkel_polytopeFindMaxEdgeCut) and a vertex reaching a wall (fcn_VSkel_polytopeFindEnclosedSpheres) at the same cut, and how fcn_VSkel_polytopeMergeIntersectingVertices handles five walls meeting at one point.');

s(end+1) = fcn_INTERNAL_entry(Name='comb', ...
    Loops={[0 0; 9 0; 9 5; 8 5; 8 2; 5 2; 5 5; 4 5; 4 2; 1 2; 1 5; 0 5]}, Event=[6 2], ...
    Description='A comb with three teeth 1 wide on a base 2 high. The three teeth close at cut 0.5 together and break off as lines. Cuts after that not worked out by hand.', ...
    CodeReached='The B009 walk of fcn_VSkel_polytopeMergeIntersectingVertices cutting one loop in several places at one cut, with several points on one edge put in order.');

s(end+1) = fcn_INTERNAL_entry(Name='plus', ...
    Loops={[1 0; 2 0; 2 1; 3 1; 3 2; 2 2; 2 3; 1 3; 1 2; 0 2; 0 1; 1 1]}, Event=[6 4 2], ExpectedFirstCut=0.5, ...
    Description='A plus sign with arms 1 wide and 1 long. At cut 0.5 the four inward corners meet at the center (1.5,1.5) and all four arms become lines at once: four splits at one point. Cuts after that not worked out by hand.', ...
    CodeReached='fcn_VSkel_polytopeMergeIntersectingVertices: four vertices meeting at one point while four parts become lines.');

s(end+1) = fcn_INTERNAL_entry(Name='T', ...
    Loops={[0 0; 6 0; 6 1; 3.5 1; 3.5 5; 2.5 5; 2.5 1; 0 1]}, Event=[6 2], ExpectedFirstCut=0.5, ...
    Description='A T: a bar 6 x 1 and a stem 1 wide and 4 long. Bar and stem both close at cut 0.5, splitting into three lines. Cuts after that not worked out by hand.', ...
    CodeReached='Several splits at one cut, where three parts become lines that meet.');

s(end+1) = fcn_INTERNAL_entry(Name='U', ...
    Loops={[0 0; 6 0; 6 5; 4 5; 4 2; 2 2; 2 5; 0 5]}, Event=[6 2], ExpectedFirstCut=1, ...
    Description='A U with arms 2 wide and a base 2 high. Arms and base all close at cut 1. Cuts after that not worked out by hand.', ...
    CodeReached='Several splits at one cut, around two inward right-angled corners.');

s(end+1) = fcn_INTERNAL_entry(Name='L, equal widths', ...
    Loops={[0 0; 4 0; 4 1; 1 1; 1 4; 0 4]}, Event=2, ExpectedFirstCut=0.5, ...
    Description='An L with both arms 1 wide. Both arms close at cut 0.5. Cuts after that not worked out by hand.', ...
    CodeReached='The parallel-wall rule with an inward corner.');

s(end+1) = fcn_INTERNAL_entry(Name='L, unequal widths', ...
    Loops={[0 0; 6 0; 6 1; 2 1; 2 5; 0 5]}, Event=[2 1], ExpectedFirstCut=0.5, ...
    Description='An L with arms 1 and 2 wide. The thin arm closes at cut 0.5, the other at 1. Cuts after that not worked out by hand.', ...
    CodeReached='The parallel-wall rule at two different cuts in one shape.');

s(end+1) = fcn_INTERNAL_entry(Name='three rooms', ...
    Loops={[0 0; 4 0; 5 3; 6 0; 10 0; 11 3; 12 0; 16 0; 16 5; 0 5]}, Event=[3 6], ...
    Description='A 16 x 5 strip with two equal notches from below (tips (5,3) and (11,3)): both tips land on the top wall at the same cut, cutting the strip into three rooms. Cuts not worked out by hand.', ...
    CodeReached='Two splits of one loop at one cut, by two tips landing on the same wall.');

s(end+1) = fcn_INTERNAL_entry(Name='star, four tips inward', ...
    Loops={[0 0; 5 3; 10 0; 7 5; 10 10; 5 7; 0 10; 3 5]}, Event=[4 6], ...
    Description='A four-pointed star whose four inward tips move toward the center (5,5) and meet there together. Cuts not worked out by hand.', ...
    CodeReached='fcn_VSkel_polytopeMergeIntersectingVertices: four tips meeting at one point (vertex on vertex, four at once).');

s(end+1) = fcn_INTERNAL_entry(Name='two rooms, neck off center', ...
    Loops={[0 0; 4 0; 4 1; 8 1; 8 0; 13 0; 13 5; 8 5; 8 2; 4 2; 4 4; 0 4]}, Event=[7 2 6], ExpectedCuts=[0; 0.5; 1.5; 2; 2.5; 3], ...
    Description=['Rooms 4 x 4 and 5 x 5 joined by a neck 1 wide (y from 1 to 2). At cut 0.5 the neck closes: its two left corners land on one spot (3.5,1.5) of the straight wall x = 3.5, and its two right corners on (8.5,1.5). ' ...
    'Those two spots stay as vertices in the middle of the rooms'' walls, 1 above the rooms'' bottoms (y = 0.5), so the rooms'' bottom corners, moving up the walls, reach them at 0.5 + 1 = 1.5. ' ...
    'The left room, now 3 x 3, finishes at 0.5 + 1.5 = 2; the right room, 4 x 4, at 0.5 + 2 = 2.5; the neck''s line, of length 5, at 0.5 + 2.5 = 3.' lineRule], ...
    CodeReached='fcn_VSkel_polytopeMergeIntersectingVertices: two vertices landing on one spot of a wall, which gave NaN directions before B009 was fixed.');

s(end+1) = fcn_INTERNAL_entry(Name='two rooms, one flat wall', ...
    Loops={[0 0; 12 0; 12 4; 8 4; 8 1; 4 1; 4 4; 0 4]}, Event=[7 6 2], ExpectedCuts=[0; 0.5; 2; 3], ...
    Description=['Two 4 x 4 rooms on one flat bottom wall, joined by a neck 1 high (y from 0 to 1). At cut 0.5 the two inward corners land on the flat bottom wall at (3.5,0.5) and (8.5,0.5); ' ...
    'the rooms, now 3 x 3, finish at 2; the neck''s line, of length 5, at 3.' lineRule], ...
    CodeReached='fcn_VSkel_polytopeMergeIntersectingVertices: two vertices landing on one straight wall at one cut, at two places.');

s(end+1) = fcn_INTERNAL_entry(Name='vertex on a wall', ...
    Loops={[0 0; 3 0; 10 0; 10 4; 0 4]}, Event=[7 10], ExpectedFirstCut=2, ...
    Description=['A 10 x 4 rectangle with an extra vertex at (3,0), in the middle of the bottom wall. That vertex moves straight up; at cut 2 the shape becomes the line from (2,2) to (8,2), of length 6, with the extra vertex at (3,2) inside it. ' ...
    'Read as one line, it finishes at its middle (5,2) at 2 + 3 = 5 (with, perhaps, an event at 3 where its left end passes the extra vertex). If the extra vertex instead cut the line into two lines (lengths 1 and 5), they would finish at 2.5 and 4.5, and the last point would be (5.5,2), not the middle. ' ...
    'Which is right is not yet decided, so ExpectedCuts is left empty.' lineRule], ...
    CodeReached='fcn_VSkel_polytopeFindUnitDirectionVectors: a vertex on a straight wall moves along the wall''s normal (B017).');

s(end+1) = fcn_INTERNAL_entry(Name='two equal rooms', ...
    Loops={[0 0; 4 0; 4 4; 0 4], [6 0; 10 0; 10 4; 6 4]}, Event=8, ExpectedCuts=[0; 2], ...
    Description='Two separate 4 x 4 squares, given as two outer loops. Each shrinks to its center at cut 2: two pieces finishing at the same cut.', ...
    CodeReached='fcn_VSkel_polytopeFindVertexSkeleton given a cell array of two loops: the cut lists of the two pieces merged into one, with one event at 2.');

s(end+1) = fcn_INTERNAL_entry(Name='two rooms, 1e-9 apart', ...
    Loops={[0 0; 4 0; 4 1.5; 8 1.5; 8 0; 12+2e-9 0; 12+2e-9 4+2e-9; 8 4+2e-9; 8 2.5; 4 2.5; 4 4; 0 4]}, Event=[9 2], ExpectedCuts=[0; 0.5; 2; 3], ...
    Description=['The two rooms of ''two rooms'', but the right room is 2e-9 wider and taller. The neck closes at 0.5; the left room finishes at 2 and the right room at 2 + 1e-9. ' ...
    'The skeleton treats cuts closer than 1e-10 times the shape size (here about 1.2e-9) as one event (Sean, D021, Q037 A), so these two come back as one event at 2, as expected. The neck''s line finishes at 3.' lineRule], ...
    CodeReached='The tolerances that decide whether two cuts are one event (fcn_VSkel_polytopeFindVertexSkeleton, fcn_VSkel_polytopeFindMaxEdgeCut).');

s(end+1) = fcn_INTERNAL_entry(Name='two rooms, rounding', ...
    Loops={twoRooms*0.3 + 0.1}, Event=[9 2 6], ExpectedCuts=[0; 0.5; 2; 3]*0.3, ...
    Description='The two rooms of ''two rooms'', scaled by 0.3 and moved by 0.1, so that the corners are numbers like 0.1 + 1.2 that are not exact in binary. Cuts 0.3 times those of ''two rooms'': 0.15, 0.6, 0.9; the two rooms finish at cuts that are equal only to rounding.', ...
    CodeReached='The tolerances that decide whether two cuts are one event, with rounding in the corners.');

s(end+1) = fcn_INTERNAL_entry(Name='repeated vertex', ...
    Loops={[0 0; 10 0; 10 0; 10 8.5; 8 10; 0 10]}, Event=10, ExpectedCuts=[0; 3; 5], ...
    Description='The shape ''square, one corner cut'' with the corner (10,0) given twice: an edge of length 0. The cuts must be those of ''square, one corner cut'': 3 and 5.', ...
    CodeReached='fcn_VSkel_polytopeFindUnitDirectionVectors: an edge of length 0 has no direction (a division by zero).');

s(end+1) = fcn_INTERNAL_entry(Name='three in a line', ...
    Loops={[0 0; 2 0; 5 0; 7 0; 10 0; 10 10; 0 10]}, Event=[10 7], ExpectedCuts=[0; 5], ...
    Description=['A 10 x 10 square with three extra vertices along the bottom wall (five vertices in a line). The skeleton''s clean-up removes vertices that lie on a straight wall (Sean, D021, Q036 A), ' ...
    'so this is just the square: one event, everything ending at the center at cut 5. (Before D021 the extra vertices made false events at cuts 2 and 3.)'], ...
    CodeReached='fcn_VSkel_polytopeFindVertexAngles at 180-degree corners, and B017 in fcn_VSkel_polytopeFindUnitDirectionVectors.');

s(end+1) = fcn_INTERNAL_entry(Name='thin spike', ...
    Loops={[0 0; 10 0; 10 10; 5.005 10; 5 30; 4.995 10; 0 10]}, Event=[10 1], ExpectedCuts=[0; 0.1/(sqrt(400.000025)-0.005); 5], ...
    Description=['A 10 x 10 square with a spike 0.01 wide and 20 long on its top. The spike''s tip moves down at about 4000 times the cut (1/sin of half its angle). ' ...
    'The tip and the spike''s two base corners meet at the point (5, 10 - c) that is c from both spike sides, at c = 0.1/(sqrt(400.000025) - 0.005) = 0.0050013 ' ...
    '(the side through (5,30) and (5.005,10) is 0.005*(20 + c)/sqrt(400.000025) from that point). What is left is the square with a vertex on its top wall, which ends at its center at cut 5.'], ...
    CodeReached='Very fast vertex speeds in fcn_VSkel_polytopeFindUnitDirectionVectors, and a very small first cut beside a large one.');

s(end+1) = fcn_INTERNAL_entry(Name='triangle', ...
    Loops={[0 0; 10 0; 5 10]}, Event=[10 1], ExpectedCuts=[0; 10/(1+sqrt(5))], ...
    Description='A triangle, the smallest polygon. All three corners reach the incenter at once, at the inradius 2*area/perimeter = 100/(10 + 2*sqrt(125)) = 10/(1 + sqrt(5)) = 3.0902.', ...
    CodeReached='fcn_VSkel_polytopeFindMaxEdgeCut with three vertices: every edge vanishes at once.');

s(end+1) = fcn_INTERNAL_entry(Name='single point', ...
    Loops={[3 4]}, Event=10, ExpectedCuts=0, ...
    Description='One point, given as the loop [3 4; 3 4]. There is nothing to shrink: the only cut is 0.', ...
    CodeReached='The input checks and the start of fcn_VSkel_polytopeFindVertexSkeleton with no edges (B016).');

s(end+1) = fcn_INTERNAL_entry(Name='single line', ...
    Loops={[0 0; 2 0]}, Event=[10 2], ExpectedCuts=[0; 1], ...
    Description=['One line segment of length 2, given as the loop [0 0; 2 0; 0 0]. Its ends move toward each other at speed 1 and meet at (1,0) at cut 1 (TEST case 20001 of the skeleton''s test script).' lineRule], ...
    CodeReached='A 3-row loop from the start: the parallel-wall rule with nothing before it.');

s(end+1) = fcn_INTERNAL_entry(Name='clockwise input', ...
    Loops={flipud(squareOneCornerCut)}, Event=10, ExpectedCuts=[0; 3; 5], BreaksDirectionRule=true, ...
    Description='The shape ''square, one corner cut'' given clockwise, as one loop. As the only loop it is an outer loop given the wrong way round: the code should turn it counter-clockwise (fcn_VSkel_fillPolytopeFieldsFromVertices does) or say so; the cuts are then 3 and 5. (With holes, D015 says a clockwise loop is a hole, so the code must not turn holes around.)', ...
    CodeReached='The direction check and reordering of fcn_VSkel_fillPolytopeFieldsFromVertices, and how fcn_VSkel_polytopeFindVertexSkeleton tells a hole from a wrongly given outer loop.');

s(end+1) = fcn_INTERNAL_entry(Name='large coordinates, shifted', ...
    Loops={squareOneCornerCut + 1e6}, Event=10, ExpectedCuts=[0; 3; 5], ...
    Description='The shape ''square, one corner cut'' moved by 1e6 in x and y: the same size, but each coordinate holds about 10 fewer digits after the point. The cuts must still be 3 and 5.', ...
    CodeReached='Fixed tolerances (such as 1E-9 or 1E-10) that are smaller than the rounding of coordinates near 1e6.');

s(end+1) = fcn_INTERNAL_entry(Name='large coordinates, scaled', ...
    Loops={twoRooms*1e5}, Event=[10 2 6], ExpectedCuts=[0; 0.5; 2; 3]*1e5, ...
    Description='The two rooms of ''two rooms'' scaled by 1e5 (coordinates up to 1.2e6). Every cut is 1e5 times larger: 5e4, 2e5, 3e5.', ...
    CodeReached='Fixed tolerances that do not grow with the size of the shape.');

s(end+1) = fcn_INTERNAL_entry(Name='small coordinates, scaled', ...
    Loops={twoRooms*1e-6}, Event=[10 2 6], ExpectedCuts=[0; 0.5; 2; 3]*1e-6, ...
    Description='The two rooms of ''two rooms'' scaled by 1e-6. Every cut is 1e-6 times as large: 5e-7, 2e-6, 3e-6. A fixed tolerance near 1e-6 would merge all of them.', ...
    CodeReached='Fixed tolerances that do not shrink with the size of the shape.');

% Shapes with holes (design sections 2, 3 and 4)
s(end+1) = fcn_INTERNAL_entry(Name='ring', ...
    Loops={[0 0; 10 0; 10 5; 0 5], [4 1; 4 4; 6 4; 6 1]}, Event=[11 6 2], ExpectedCuts=[0; 0.5; 2; 2.5], HasHoles=true, ...
    Description=['The 10 x 5 rectangle with the hole from 4 to 6 in x and 1 to 4 in y (design section 2; case 2001 of the EnclosedSpheres test script). ' ...
    'At cut 0.5 the hole meets the bottom and top walls at once (a join and a split at the same cut): the ring becomes two 3 x 4 rooms, left and right, and the strips above and below the hole become lines of length 3. ' ...
    'The rooms become lines of length 1 at 0.5 + 1.5 = 2, when the strips'' lines also finish (0.5 + 3/2); the rooms'' lines finish at 2.5.' lineRule], ...
    CodeReached='Design section 3: the join in fcn_VSkel_polytopeMergeIntersectingVertices together with a split, and the grouping of loops into pieces in fcn_VSkel_polytopeFindVertexSkeleton.');

s(end+1) = fcn_INTERNAL_entry(Name='off-center hole', ...
    Loops={[0 0; 10 0; 10 6; 0 6], [3 1; 3 3.5; 5 3.5; 5 1]}, Event=[11 2], ExpectedCuts=[0; 0.5; 1.25; 1.5; 2; 2.5; 3; 3.5], HasHoles=true, ...
    Description=['A 10 x 6 rectangle with the hole from 3 to 5 in x and 1 to 3.5 in y: 1 from the bottom wall, 2.5 from the top wall. All walls are straight up or across, so the cuts follow from the gaps. ' ...
    'Cut 0.5: the hole joins the bottom wall (one hole fewer, still one piece); the strip under it becomes a line from x = 2.5 to 5.5. ' ...
    'Cut 1.25: the hole''s top meets the top wall: a split into a left piece (x from 1.25 to 1.75) and a right piece (x from 6.25 to 8.75); the strip above the hole becomes a line from x = 1.75 to 6.25. ' ...
    'Cut 1.5: the left piece becomes a line of length 3; cut 2: the bottom line finishes (0.5 + 3/2); cut 2.5: the right piece becomes a line of length 1; cut 3: the left and right lines finish; cut 3.5: the top line finishes (1.25 + 4.5/2).' lineRule], ...
    CodeReached='Design section 3: a join first (hole onto the outer wall), and a split later.');

s(end+1) = fcn_INTERNAL_entry(Name='two holes', ...
    Loops={[0 0; 12 0; 12 6; 0 6], [2 1.5; 2 4.5; 5 4.5; 5 1.5], [6 1.5; 6 4.5; 9 4.5; 9 1.5]}, Event=[11 2], ExpectedFirstCut=0.5, HasHoles=true, ...
    Description='A 12 x 6 rectangle with two 3 x 3 holes 1 apart. At cut 0.5 the wall between the holes closes: the two holes join each other. At 0.75 both holes reach the top and bottom walls. Cuts after 0.5 not worked out by hand.', ...
    CodeReached='Design section 3: a join of two holes (a hole''s corner landing on another hole) in fcn_VSkel_polytopeMergeIntersectingVertices.');

s(end+1) = fcn_INTERNAL_entry(Name='hole in an L', ...
    Loops={[0 0; 10 0; 10 4; 4 4; 4 10; 0 10], [1.5 1; 1.5 2.5; 3 2.5; 3 1]}, Event=[11 4], ExpectedFirstCut=0.5, HasHoles=true, ...
    Description='An L with arms 4 wide and a 1.5 x 1.5 hole in its corner, 1 above the bottom wall. At cut 0.5 the hole joins the bottom wall; at 0.75 the hole''s top-right corner meets the L''s inward corner (4,4), vertex on vertex, and the hole reaches the left wall. Cuts after 0.5 not worked out by hand.', ...
    CodeReached='Design section 3: a join, then a hole''s corner meeting an inward corner of the outline.');

s(end+1) = fcn_INTERNAL_entry(Name='hole with a sharp corner', ...
    Loops={[0 0; 10 0; 10 8; 0 8], [5 1; 3 5; 7 5]}, Event=[11 3], ExpectedFirstCut=1/(1+sqrt(5)), HasHoles=true, ...
    Description='A 10 x 8 rectangle with a triangular hole whose sharp corner (5,1) points down at the bottom wall. That corner moves down at speed sqrt(5) (1/sin of half its angle, atan(1/2)) and lands on the bottom wall when 1 - sqrt(5)*c = c, at c = 1/(1 + sqrt(5)) = 0.3090: a join by a single vertex. Cuts after that not worked out by hand.', ...
    CodeReached='Design section 3: the join by one vertex of a hole landing on the outer wall (fcn_VSkel_polytopeFindMinimumEnclosedSphere with a cell array of loops; the splice in fcn_VSkel_polytopeMergeIntersectingVertices).');

s(end+1) = fcn_INTERNAL_entry(Name='hole corner on outer corner', ...
    Loops={[0 0; 10 0; 10 10; 0 10], [2 2; 2 4; 4 4; 4 2]}, Event=[11 4 2], ExpectedFirstCut=1, HasHoles=true, ...
    Description='A 10 x 10 square with a 2 x 2 hole 2 from the bottom and left walls. The hole''s corner (2,2) moves toward the outer corner (0,0), and they meet at (1,1) at cut 1, when the strips below and left of the hole also close: vertex on vertex and two joins at once. Cuts after that not worked out by hand.', ...
    CodeReached='Design section 3: a hole''s corner landing exactly on an outer corner (vertex on vertex across two loops).');

% The wrong-hole cases of design section 7: the clean-up must fix them
s(end+1) = fcn_INTERNAL_entry(Name='cutaway', ...
    Loops={[0 0; 10 0; 10 6; 0 6], [4 -1; 4 2; 6 2; 6 -1]}, Event=11, HasHoles=true, IsCleanupCase=true, ...
    Description='Design section 7, case 1: a hole (4 to 6 in x, -1 to 2 in y) that crosses the bottom wall. The clean-up should turn it into a notch in the outline, with no hole, and warn (VSkel:holeNotInside). Cuts not worked out by hand.', ...
    CodeReached='Design section 7: the polyshape clean-up at the start of fcn_VSkel_polytopeFindVertexSkeleton (a cutaway becomes a notch).');

s(end+1) = fcn_INTERNAL_entry(Name='cut-through', ...
    Loops={[0 0; 10 0; 10 6; 0 6], [4 -1; 4 7; 6 7; 6 -1]}, Event=[11 2 8], ExpectedCuts=[0; 2; 3], HasHoles=true, IsCleanupCase=true, ...
    Description=['Design section 7, case 2: a hole (4 to 6 in x, -1 to 7 in y) that cuts right through the shape. The clean-up should give two 4 x 6 pieces, and warn. Each becomes a line of length 2 at cut 2 and finishes at 3.' lineRule], ...
    CodeReached='Design section 7: the clean-up splitting the shape into two pieces.');

s(end+1) = fcn_INTERNAL_entry(Name='hole outside', ...
    Loops={[0 0; 10 0; 10 6; 0 6], [12 1; 12 3; 14 3; 14 1]}, Event=11, ExpectedCuts=[0; 3; 5], HasHoles=true, IsCleanupCase=true, ...
    Description=['Design section 7, case 3: a hole wholly outside the shape. The clean-up should ignore it, and warn. The 10 x 6 rectangle then becomes a line of length 4 at cut 3 and finishes at 5.' lineRule], ...
    CodeReached='Design section 7: the clean-up dropping a hole that is not inside any outer loop.');

s(end+1) = fcn_INTERNAL_entry(Name='overlapping holes', ...
    Loops={[0 0; 10 0; 10 6; 0 6], [2 2; 2 4; 5 4; 5 2], [4 1; 4 3; 7 3; 7 1]}, Event=11, HasHoles=true, IsCleanupCase=true, ...
    Description='Design section 7, case 4: two holes that overlap. The clean-up should make them one hole, and warn. Cuts not worked out by hand.', ...
    CodeReached='Design section 7: the clean-up joining overlapping holes into one.');

s(end+1) = fcn_INTERNAL_entry(Name='hole touching outline, edge', ...
    Loops={[0 0; 10 0; 10 6; 0 6], [4 0; 4 2; 6 2; 6 0]}, Event=11, HasHoles=true, IsCleanupCase=true, ...
    Description='Design section 7, case 5: a hole whose bottom edge lies on the bottom wall. The clean-up should turn it into a notch, and warn. Cuts not worked out by hand.', ...
    CodeReached='Design section 7: the clean-up of a hole touching the outline along an edge.');

s(end+1) = fcn_INTERNAL_entry(Name='hole touching outline, point', ...
    Loops={[0 0; 10 0; 10 6; 0 6], [5 0; 4 2; 6 2]}, Event=11, HasHoles=true, IsCleanupCase=true, ...
    Description='Design section 7, case 5: a triangular hole whose corner (5,0) touches the bottom wall at one point. The clean-up should turn it into a notch, and warn. Cuts not worked out by hand.', ...
    CodeReached='Design section 7: the clean-up of a hole touching the outline at one point.');

% Shapes grown from a seed (Sean, 12:59): the seed is the shape at the
% moment of the event; each of its walls is moved outward by d, with
% mitered corners (fcn_INTERNAL_growLoops). Shrinking by d brings it back
% to the seed exactly, so the event happens at a cut of exactly d, for any
% angles. growNote is added to each Description.
growNote = ' Built backwards: the seed (the shape at the moment of the event) was grown outward by d, every wall moved out by d with mitered corners, no wall vanishing; shrinking by d gives the seed back, so the event is at a cut of exactly d.';

s(end+1) = fcn_INTERNAL_entry(Name='grown tips touch', ...
    Loops=fcn_INTERNAL_growLoops({[0 0; 3.7 0; 5 5; 6.1 0; 10 0; 10 10; 6.9 10; 5 5; 4.2 10; 0 10]}, 0.3), ...
    Event=[4 3], ExpectedFirstCut=0.3, ...
    Description=['A 10 x 10 square with a notch from below and a notch from above, of different widths and slopes, grown by d = 0.3 from the seed whose two notch tips touch at (5,5). ' ...
    'The two tips move at different speeds and meet exactly, vertex on vertex, at cut 0.3, splitting the shape. Cuts after that not worked out.' growNote], ...
    CodeReached='fcn_VSkel_polytopeMergeIntersectingVertices: true vertex-to-vertex contact of two tips with unequal angles.');

s(end+1) = fcn_INTERNAL_entry(Name='grown tip on a wall', ...
    Loops=fcn_INTERNAL_growLoops({[0 0; 4.1 0; 5.3 4; 6.6 0; 10 0; 10 4; 0 4]}, 0.2), ...
    Event=3, ExpectedFirstCut=0.2, ...
    Description=['A 10 x 4 rectangle with a lopsided notch from below, grown by d = 0.2 from the seed whose notch tip touches the top wall at (5.3,4), away from any corner. ' ...
    'The tip lands exactly on the top wall at cut 0.2, splitting the shape. Cuts after that not worked out.' growNote], ...
    CodeReached='fcn_VSkel_polytopeFindEnclosedSpheres and fcn_VSkel_polytopeFindMinimumEnclosedSphere: a tip landing exactly on a wall, then the split.');

s(end+1) = fcn_INTERNAL_entry(Name='grown two splits at once', ...
    Loops=fcn_INTERNAL_growLoops({[0 0; 2.1 0; 3.3 6; 4.4 0; 7.5 0; 8.2 3.1; 9.3 0; 12 0; 12 6; 9.6 6; 8.2 3.1; 7.1 6; 0 6]}, 0.25), ...
    Event=[6 3 4], ExpectedFirstCut=0.25, ...
    Description=['A 12 x 6 rectangle grown by d = 0.25 from a seed with two contacts at once: on the left, the tip of a notch from below touches the top wall at (3.3,6); on the right, the tips of a notch from below and a notch from above touch at (8.2,3.1). ' ...
    'So at exactly cut 0.25 the shape splits twice, by two different events (a tip on a wall, and two tips meeting), into three pieces. Cuts after that not worked out.' growNote], ...
    CodeReached='Two splits of different kinds at one cut in fcn_VSkel_polytopeMergeIntersectingVertices.');

s(end+1) = fcn_INTERNAL_entry(Name='grown hole corner on wall', ...
    Loops=fcn_INTERNAL_growLoops({[0 0; 10 0; 10 6; 0 6], [4.37 0; 3.1 2.9; 6.2 3.4]}, 0.4), ...
    Event=[11 3], ExpectedFirstCut=0.4, HasHoles=true, ...
    Description=['A 10 x 6 rectangle with a triangular hole, grown by d = 0.4 from the seed whose hole corner touches the bottom wall at (4.37,0) (growing the shape makes the hole smaller). ' ...
    'The hole''s corner lands exactly on the bottom wall at cut 0.4: a join by one vertex. Cuts after that not worked out.' growNote], ...
    CodeReached='Design section 3: the join of a hole''s corner onto the outer wall, at an exact cut.');

% Showcase shapes: several events in one object, for demos (Sean, 12:44)
s(end+1) = fcn_INTERNAL_entry(Name='showcase floor plan', ...
    Loops={[1 0; 6 0; 6 2.5; 12 2.5; 12 0; 15 0; 16 3; 17 0; 20 0; 20 8; 19.4 8; 19.4 14; 18 14; 18 8; 17 8; 16 5; 15 8; 12 8; 12 3.5; 6 3.5; 6 6; 0 6; 0 1]}, ...
    Event=[4 2 6 1 7 8], ExpectedCuts=[0; 1/sqrt(10); 0.5; 0.7; 1.3; 1+1/sqrt(2); 9/(2+sqrt(10)); 12/(3+sqrt(10)); 13/(3+sqrt(10)); 3; 3.7; 4], ...
    Description=['A floor plan: a 6 x 6 room on the left with its bottom-left corner cut off (from (0,1) to (1,0)), a corridor 1 wide (y from 2.5 to 3.5) to an 8 x 8 hall on the right, ' ...
    'two V-shaped notches into the hall, from below (tip (16,3)) and from above (tip (16,5)), sides of slope 3, and a thin wing 1.4 wide and 6 long on top of the hall (x from 18 to 19.4). ' ...
    'Worked by hand, and the same as the skeleton gave on 2026-12-13: ' ...
    'cut 1/sqrt(10) = 0.316, the two notch tips (each moving at speed sqrt(10)) meet vertex to vertex at (16,4), splitting the hall into west and east parts; ' ...
    'cut 0.5, the corridor closes into the line from (5.5,3) to (12.5,3), splitting off the room; ' ...
    'cut 0.7, the wing closes into the line from (18.7,7.3) to (18.7,13.3); ' ...
    'cut 1.3, the east part''s top-right corner (20-c, 8-c) reaches the point where the wing broke off (x = 18.7); ' ...
    'cut 1 + 1/sqrt(2) = 1.707, the room''s cut corner vanishes (the point (c,c) is c from the cut edge x + y = 1); ' ...
    'cut 9/(2 + sqrt(10)) = 1.743, the bottom and top walls of the west and east parts vanish, leaving two triangles; ' ...
    'cut 12/(3 + sqrt(10)) = 1.947, the west triangle''s lower corner, moving up its wall at speed 3 + sqrt(10), reaches the point where the corridor broke off (y = 3); ' ...
    'cut 13/(3 + sqrt(10)) = 2.110, both triangles end at their incenters, (14.11,4) and (17.89,4) (x = 12 + c and x = 20 - c);' ...
    'cut 3, the room ends at its center; cut 3.7, the wing''s line ends (0.7 + 6/2); cut 4, the corridor''s line ends (0.5 + 7/2). ' ...
    'So: vertex-to-vertex contact, splits, parts becoming lines, a corner collapse, and pieces finishing at five different cuts.' lineRule], ...
    CodeReached='Most of the 2D code in one run: vertex-to-vertex contact and splits in fcn_VSkel_polytopeMergeIntersectingVertices, the parallel-wall rule, edge collapses, and pieces finishing at different cuts.');

s(end+1) = fcn_INTERNAL_entry(Name='showcase warehouse', ...
    Loops={[0 0; 20 0; 20 10; 12 10; 12 7; 8 7; 8 10; 0 10], [4 1; 4 2; 5 2; 5 1], [6.5 1.8; 6.5 3.2; 8 3.2; 8 1.8]}, ...
    Event=[11 2 6 8], ExpectedFirstCut=0.5, HasHoles=true, ...
    Description=['A warehouse 20 x 10 with a loading-dock notch in its top wall (x from 8 to 12, down to y = 7), a pillar hole P1 (4 to 5 in x, 1 to 2 in y) near the bottom wall, and a second hole P2 (6.5 to 8 in x, 1.8 to 3.2 in y) near P1. ' ...
    'All walls are straight up or across, so the events follow from the gaps (worked by hand, roughly): cut 0.5, P1 joins the bottom wall (its strip becomes a line); ' ...
    'cut 0.75, P2 joins P1 (a hole meeting a hole); cut 0.9, P2 reaches the bottom wall; cut 1.9, the top of P2 meets the bottom of the dock notch, which splits the warehouse into a west piece and an east piece; ' ...
    'the west piece finishes at about 3.4, the east piece becomes a line at about 4 and finishes at about 5: pieces finishing at different cuts. More events (corners reaching the points where lines broke off, and the lines finishing) come in between. ExpectedCuts not worked out exactly.'], ...
    CodeReached='Design section 3 in one run: joins of a hole to the outline and of a hole to a hole, then a split, and pieces with holes finishing at different cuts.');

s(end+1) = fcn_INTERNAL_entry(Name='showcase cleanup', ...
    Loops={[0 0; 16 0; 16 6; 10 6; 10 10; 0 10], [3 8; 3 12; 5 12; 5 8], [11 1.5; 11 4; 13 4; 13 1.5]}, ...
    Event=[11 2 6], ExpectedFirstCut=0.75, HasHoles=true, IsCleanupCase=true, ...
    Description=['An L-shaped outline (16 x 6 below, 10 x 10 on the left) with hole A (3 to 5 in x, 8 to 12 in y) that crosses the top wall, and hole B (11 to 13 in x, 1.5 to 4 in y) inside the lower arm. ' ...
    'The clean-up should turn A into a notch in the top wall (and warn, VSkel:holeNotInside) and keep B as a hole. Then, worked by hand from the gaps, roughly: ' ...
    'cut 0.75, B joins the bottom wall; cut 1, B''s top meets the top of the lower arm, cutting off its east end (x from 13 to 16), which becomes a line at 1.5 and finishes at 3; ' ...
    'the main piece, with the notch, finishes last, at about 4 to 5. ExpectedCuts not worked out exactly.'], ...
    CodeReached='Design section 7 then section 3: the clean-up (a notch from a hole crossing the outline, a hole kept), then a join and a split.');

% Walkway shapes for the walkway demo's three cases (Sean, 2026-12-14
% 06:41, W022): "loop only" and "loop and branch" (the showcase floor plan
% above is "branch only")
s(end+1) = fcn_INTERNAL_entry(Name='warehouse with perimeter pillars', ...
    Loops={[0 0; 24 0; 24 14; 0 14], ...
    [2.5 2.5; 2.5 3.5; 3.5 3.5; 3.5 2.5], [11 2.1; 11 3.1; 12 3.1; 12 2.1], [20 2.7; 20 3.7; 21 3.7; 21 2.7], ...
    [20.5 10.3; 20.5 11.3; 21.5 11.3; 21.5 10.3], [12 10.7; 12 11.7; 13 11.7; 13 10.7], [2.7 10.5; 2.7 11.5; 3.7 11.5; 3.7 10.5], ...
    [2.3 6.5; 2.3 7.5; 3.3 7.5; 3.3 6.5]}, ...
    Event=[11 2 8], ExpectedFirstCut=1.05, HasHoles=true, ...
    Description=['A warehouse 24 x 14 with seven 1 x 1 pillars (holes) near its walls, placed a little unevenly (centres about 3 m from the walls) so that few events fall at one cut: ' ...
    'three along the bottom wall, two along the top, one at the middle of the left wall, one near the top-right corner. ' ...
    'Worked by hand: cut 1.05, the pillar at x 11 to 12 joins the bottom wall (its gap is 2.1, and a pillar''s face is parallel to the wall, so the strip between them becomes a line). ' ...
    'Then each pillar joins its nearest wall in turn. With Levels=Inf the pruned skeleton is loops only, one round each pillar, joined into one network (no branch left; measured 2026-12-14: Levels=1 already gives this, 416 of 616 paths). ExpectedCuts not worked out.'], ...
    CodeReached='Design section 3: many holes, each joining the outline at a different cut; the walkway demo''s "loop only" case (fcn_VSkel_pruneVertexSkeleton).');

s(end+1) = fcn_INTERNAL_entry(Name='showcase floor plan with loop', ...
    Loops={[1 0; 6 0; 6 2.5; 12 2.5; 12 0; 15 0; 16 3; 17 0; 20 0; 20 8; 19.4 8; 19.4 14; 18 14; 18 13; 2.5 13; 2.5 6; 0 6; 0 1], ...
    [3.5 6; 3.5 12; 18 12; 18 8; 17 8; 16 5; 15 8; 12 8; 12 3.5; 6 3.5; 6 6]}, ...
    Event=[4 11 2], ExpectedFirstCut=1/sqrt(10), HasHoles=true, ...
    Description=['The showcase floor plan with a corridor through its unused top-left space: from the top of the left room (x from 2.5 to 3.5) up to y = 13, then east (y from 12 to 13) to the left wall of the wing (x = 18). ' ...
    'The corridors close a loop (room, corridor, hall, wing, top corridor, room), so the space they enclose is a hole: it runs from the room''s top wall, round the hall''s top notch, to the wing. ' ...
    'Worked by hand: cut 1/sqrt(10) = 0.316, the two notch tips meet at (16,4), as in the showcase floor plan; cut 0.5, the three 1 m corridors close into lines. ExpectedCuts not worked out. ' ...
    'With Levels=1 the pruned skeleton keeps the loop and the main branches; with Levels=Inf only the loop.'], ...
    CodeReached='Design section 3 with a hole that is the space inside a ring of corridors; the walkway demo''s "loop and branch" case (fcn_VSkel_pruneVertexSkeleton).');

% A real bush outline for the timing demo (VertexSkeleton W025; Sean,
% 2026-12-14, Q057, Q063 A, Q064 A)
s(end+1) = fcn_INTERNAL_entry(Name='single bush', ...
    Loops={[-0.039 -0.865; -0.038 -0.864; 0.212 -0.638; 0.253 -0.440; 0.308 -0.381; 0.416 -0.400; 0.450 -0.516; 0.584 -0.527; 0.648 -0.484; 0.787 -0.487; 0.915 -0.370; 1.014 -0.394; 1.116 -0.265; 1.233 -0.247; 1.305 -0.289; 1.324 0.022; 1.415 0.118; 1.421 0.199; 1.404 0.298; 1.316 0.345; 1.210 0.278; 0.988 0.299; 0.896 0.351; 0.774 0.494; 0.834 0.641; 0.811 0.665; 0.616 0.654; 0.427 0.769; 0.356 0.726; 0.223 0.740; 0.149 0.654; 0.073 0.638; -0.089 0.678; -0.345 0.880; -0.434 0.729; -0.461 0.593; -0.517 0.543; -0.629 0.563; -0.666 0.682; -0.823 0.717; -0.887 0.682; -0.910 0.554; -0.811 0.529; -0.778 0.422; -0.910 0.194; -0.872 0.134; -0.868 -0.010; -1.073 -0.167; -1.038 -0.324; -0.876 -0.452; -0.788 -0.684; -0.672 -0.812; -0.532 -0.818; -0.441 -0.774; -0.335 -0.830; -0.168 -0.819]}, ...
    Event=[1 3], ...
    Description=['The outline of a real bush, 2.49 x 1.75 m (56 corners), traced by colour from the photo Images/SingleBush/SingleBush.jpg (Sonny Baccam, Unsplash; ' ...
    'scaled to 2.5 m wide), then smoothed by closing (grown by 10 cm with round corners, shrunk back by 10 cm, which fills the small bays between leaves) ' ...
    'and simplified to within 2 cm, rounded to the millimetre. Without the smoothing, the sharp notches of a traced outline cut deep wedges into the ' ...
    'mitered offset the skeleton gives (D036). Measured 2026-12-14: 54 events, the first at 0.0023 m (two corners 1.4 mm apart), the last at 0.627 m; ' ...
    'the shape at 0.2 m matches polybuffer (mitered) to 5e-9 m^2. ExpectedCuts not worked out by hand.'], ...
    CodeReached='Many edge collapses and inward corners at uneven spacing, as in a real outline; the timing demo''s real bush (W025).');

% Outlines drawn by Claude as coordinate lists for the 2026-12-16 research
% cards (Q140 A: drawn, nothing downloaded), moved here for the fields
% tests and demo (VertexSkeleton card #1, Q173, D069). Rough tracings from
% memory, in metres, complex and not symmetric, like a cutout seen by a
% camera.
drawnText = ' Drawn by Claude as a coordinate list (Q140 A), a rough tracing from memory, not symmetric. ExpectedCuts not worked out by hand.';
s(end+1) = fcn_INTERNAL_entry(Name='drawn pedestrian', ...
    Loops={[-0.30 0.00; -0.12 0.00; -0.10 0.05; 0.00 0.45; 0.05 0.80; 0.15 0.45; 0.22 0.05; 0.20 0.00; 0.42 0.00; 0.42 0.05; ...
    0.30 0.10; 0.25 0.48; 0.15 0.90; 0.16 1.05; 0.30 0.95; 0.34 0.92; 0.36 0.97; 0.22 1.12; 0.14 1.40; 0.10 1.47; ...
    0.13 1.52; 0.14 1.60; 0.11 1.70; 0.04 1.75; -0.05 1.71; -0.08 1.62; -0.05 1.52; -0.04 1.47; -0.14 1.40; -0.20 1.15; ...
    -0.30 0.95; -0.27 0.92; -0.22 0.97; -0.11 1.15; -0.10 0.92; -0.12 0.85; -0.20 0.45; -0.30 0.07; -0.32 0.03]}, ...
    Event=[1 3], ...
    Description=['A walking pedestrian, facing right, 1.75 m tall: back leg, front leg, arms swinging, head (39 corners).' drawnText], ...
    CodeReached='Thin limbs and inward corners at uneven spacing; the fields tests and demo (card #1).');

s(end+1) = fcn_INTERNAL_entry(Name='drawn horse', ...
    Loops={[0.30 0.00; 0.42 0.00; 0.42 0.10; 0.45 0.45; 0.55 0.70; 0.58 0.45; 0.60 0.10; 0.62 0.00; 0.74 0.00; 0.72 0.10; ...
    0.70 0.45; 0.80 0.68; 1.30 0.68; 1.34 0.45; 1.34 0.10; 1.33 0.00; 1.45 0.00; 1.45 0.10; 1.46 0.45; 1.55 0.70; ...
    1.60 0.45; 1.58 0.10; 1.56 0.00; 1.68 0.00; 1.68 0.10; 1.72 0.45; 1.78 0.80; 1.85 1.05; 1.95 1.30; 2.15 1.55; ...
    2.35 1.40; 2.45 1.45; 2.40 1.60; 2.20 1.80; 2.12 1.92; 2.06 1.82; 1.95 1.75; 1.70 1.45; 1.50 1.40; 0.90 1.30; ...
    0.50 1.35; 0.30 1.25; 0.15 1.10; 0.05 0.70; 0.12 0.70; 0.22 1.00; 0.28 1.05; 0.30 0.75; 0.32 0.45; 0.30 0.10]}, ...
    Event=[1 3], ...
    Description=['A horse, side view, facing right, about 2.45 m long: four legs, neck, head with an ear, tail (50 corners).' drawnText], ...
    CodeReached='Four thin legs and a neck, many inward corners; the fields tests and demo (card #1).');

s(end+1) = fcn_INTERNAL_entry(Name='drawn tree', ...
    Loops={[-0.25 0.00; 0.25 0.00; 0.22 1.50; 0.90 2.40; 1.40 2.60; 1.35 2.80; 0.85 2.65; 0.45 2.30; 0.40 3.20; 0.55 3.90; ...
    0.50 4.00; 0.30 3.40; 0.10 4.10; -0.05 4.05; 0.02 3.30; -0.15 3.00; -0.30 3.60; -0.42 3.55; -0.25 2.70; -0.30 2.30; ...
    -1.00 2.90; -1.50 3.00; -1.48 2.82; -1.00 2.65; -0.25 1.90; -0.22 1.50]}, ...
    Event=[1 3], ...
    Description=['A bare tree, 4.1 m tall: a trunk, a left and a right branch, a centre branch with three twigs (26 corners).' drawnText], ...
    CodeReached='Branches that end in sharp tips; the fields tests and demo (card #1).');

s(end+1) = fcn_INTERNAL_entry(Name='drawn cyclist', ...
    Loops={[0.00 0.10; 0.10 0.00; 0.25 0.00; 0.35 0.10; 0.38 0.22; 0.55 0.30; 0.95 0.30; 1.12 0.22; 1.15 0.10; 1.25 0.00; ...
    1.40 0.00; 1.50 0.10; 1.50 0.25; 1.40 0.35; 1.25 0.38; 1.18 0.60; 1.25 0.95; 1.20 1.00; 1.05 0.90; 0.90 1.30; ...
    1.00 1.40; 0.97 1.52; 0.85 1.55; 0.78 1.45; 0.80 1.35; 0.55 1.25; 0.50 0.95; 0.70 0.65; 0.55 0.45; 0.35 0.38; ...
    0.25 0.38; 0.10 0.35; 0.00 0.25]}, ...
    Event=[1 3], ...
    Description=['A cyclist seen from the side, riding right: two wheels as octagons joined by the frame, rider bent forward, as one loop (33 corners).' drawnText], ...
    CodeReached='Two round lobes joined by a thin frame; the fields tests and demo (card #1).');

s(end+1) = fcn_INTERNAL_entry(Name='drawn dog', ...
    Loops={[0.10 0.00; 0.18 0.00; 0.18 0.30; 0.22 0.30; 0.24 0.00; 0.32 0.00; 0.30 0.35; 0.60 0.33; 0.62 0.00; 0.70 0.00; ...
    0.70 0.30; 0.74 0.30; 0.78 0.00; 0.86 0.00; 0.84 0.40; 0.90 0.55; 1.02 0.75; 0.98 0.78; 0.86 0.62; 0.80 0.60; ...
    0.30 0.62; 0.18 0.78; 0.12 0.80; 0.05 0.74; -0.08 0.70; -0.08 0.64; 0.04 0.60; 0.10 0.45]}, ...
    Event=[1 3], ...
    Description=['A dog standing, facing left, about 1.1 m long: four legs, raised tail (28 corners).' drawnText], ...
    CodeReached='Four short legs with narrow gaps between them; the fields tests and demo (card #1).');

% Random shapes, made from a seed (see fcn_INTERNAL_makeRandomShape)
s(end+1) = fcn_INTERNAL_entry(Name='random convex', ...
    RandomKind='convex', Event=1, ...
    Description='A random convex shape: the convex hull of 5 to 12 random points in a 10 x 10 square. Made from the Seed option.', ...
    CodeReached='Edge collapses one after another, for volume.');

s(end+1) = fcn_INTERNAL_entry(Name='random right-angled', ...
    RandomKind='right-angled', Event=[2 6 7 8], ...
    Description='A random shape with only right angles: 3 to 7 columns of whole-number widths (1 to 3), each with a whole-number bottom (0 to 2) and height (1 to 4), touching their neighbours by at least 1. Whole numbers make many events fall at the same cut. Made from the Seed option.', ...
    CodeReached='Parallel walls, several splits at one cut, and vertices landing on straight walls, for volume.');

s(end+1) = fcn_INTERNAL_entry(Name='random star', ...
    RandomKind='star', Event=[1 3 4], ...
    Description='A random star with 5 to 9 sharp tips: tips 6 to 10 from the center, inward corners 1 to 3 from it, angles evenly spaced with a random shift. Made from the Seed option.', ...
    CodeReached='Sharp tips and inward corners meeting, for volume.');

s(end+1) = fcn_INTERNAL_entry(Name='random with holes', ...
    RandomKind='with holes', Event=11, HasHoles=true, ...
    Description='A random rectangle (12 to 20 by 8 to 14) with 1 to 3 random convex holes, each in its own slice of the rectangle at least 1 from the walls and 2 from the next hole, so the holes are wholly inside and do not touch. Made from the Seed option.', ...
    CodeReached='Design section 3 with holes of any shape, for volume.');

s(end+1) = fcn_INTERNAL_entry(Name='random bush', ...
    RandomKind='bush', Event=[1 3], ...
    Description=['A random bush as seen from above: 48 corners round a center, with 6 to 9 rounded lobes of random size and deep notches between them; ' ...
    '0.6 to 1.44 m from the center (about 1.2 to 2.9 m across). The timing demo''s field of bushes (W025, Q057 A3). Made from the Seed option.'], ...
    CodeReached='Many edge collapses and inward corners, as in a real outline, for volume.');

s(end+1) = fcn_INTERNAL_entry(Name='rooms and hallways', ...
    RandomKind='rooms', Event=[1 2 3 6 8], ...
    Description=['A long map like that of a Dungeons and Dragons game: a row of rooms (rectangles, rooms with cut corners, round rooms, six-sided rooms, and some with a side room up or down a short hallway), ' ...
    'joined by hallways, some with a bend. Much longer in x than in y, one loop, no holes. The NumRooms option sets its length, about 14 m a room. Made from the Seed option (Sean, 2026-12-26, Q209 A).'], ...
    CodeReached='A shape whose skeleton is found at one end without the other: the locality and convex-pieces demos, and times against size.');
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% END of EDIT HERE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

allShapes = s(:);
end % Ends fcn_INTERNAL_shapeList

%% fcn_INTERNAL_entry
function entry = fcn_INTERNAL_entry(options)
% Makes one entry of the shape list. Options not given take the defaults
% below. ExpectedFirstCut is filled from ExpectedCuts when that is known.
arguments
    options.Name = ''
    options.Loops = {}
    options.RandomKind = ''
    options.Event = []
    options.ExpectedCuts = []
    options.ExpectedFirstCut = []
    options.HasHoles = false
    options.IsCleanupCase = false
    options.BreaksDirectionRule = false
    options.Description = ''
    options.CodeReached = ''
end
entry.Name = options.Name;
entry.Description = options.Description;
entry.Event = options.Event;
entry.CodeReached = options.CodeReached;
entry.ExpectedCuts = options.ExpectedCuts(:);
entry.ExpectedFirstCut = options.ExpectedFirstCut;
if isempty(entry.ExpectedFirstCut) && length(entry.ExpectedCuts)>=2
    entry.ExpectedFirstCut = entry.ExpectedCuts(2);
end
entry.HasHoles = options.HasHoles;
entry.IsCleanupCase = options.IsCleanupCase;
entry.BreaksDirectionRule = options.BreaksDirectionRule;
entry.Loops = options.Loops;
entry.RandomKind = options.RandomKind;
end % Ends fcn_INTERNAL_entry

%% fcn_INTERNAL_makeRandomShape
function loops = fcn_INTERNAL_makeRandomShape(randomKind, randomStream, NumRooms)
% Makes a random shape of the given kind. Every random number comes from
% randomStream, so the same seed gives the same shape and MATLAB's own
% random numbers are not touched. The loops come out closed.
switch randomKind
    case 'convex'
        % The convex hull of random points. convhull gives the hull
        % counter-clockwise, closed, and leaves out points in a line.
        Npoints = randi(randomStream,[5 12]);
        points = 10*rand(randomStream,Npoints,2);
        hullIndices = convhull(points(:,1),points(:,2));
        loops = {points(hullIndices,:)};

    case 'right-angled'
        % Columns side by side, each touching the one before it by at
        % least 1, so the outline is one simple loop
        Ncolumns = randi(randomStream,[3 7]);
        widths = randi(randomStream,[1 3],Ncolumns,1);
        xEdges = [0; cumsum(widths)];
        bottoms = zeros(Ncolumns,1);
        tops = zeros(Ncolumns,1);
        bottoms(1) = randi(randomStream,[0 2]);
        tops(1) = bottoms(1) + randi(randomStream,[1 4]);
        for ith_column = 2:Ncolumns
            overlap = 0;
            while overlap<1
                bottoms(ith_column) = randi(randomStream,[0 2]);
                tops(ith_column) = bottoms(ith_column) + randi(randomStream,[1 4]);
                overlap = min(tops(ith_column),tops(ith_column-1)) - max(bottoms(ith_column),bottoms(ith_column-1));
            end
        end

        % Walk along the bottoms from left to right, then back along the
        % tops from right to left: counter-clockwise
        points = zeros(4*Ncolumns,2);
        for ith_column = 1:Ncolumns
            points(2*ith_column-1,:) = [xEdges(ith_column)   bottoms(ith_column)];
            points(2*ith_column,:)   = [xEdges(ith_column+1) bottoms(ith_column)];
        end
        for ith_column = Ncolumns:-1:1
            rowsSoFar = 2*Ncolumns + 2*(Ncolumns-ith_column);
            points(rowsSoFar+1,:) = [xEdges(ith_column+1) tops(ith_column)];
            points(rowsSoFar+2,:) = [xEdges(ith_column)   tops(ith_column)];
        end
        points = fcn_INTERNAL_removeRepeatsAndStraights(points);
        loops = {[points; points(1,:)]};

    case 'star'
        % Points around the center at increasing angles (so the loop is
        % counter-clockwise), far out for the tips and close in between
        Ntips = randi(randomStream,[5 9]);
        angleStep = pi/Ntips;
        angles = (0:2*Ntips-1)'*angleStep + (rand(randomStream,2*Ntips,1)-0.5)*0.5*angleStep;
        radii = zeros(2*Ntips,1);
        radii(1:2:end) = 6 + 4*rand(randomStream,Ntips,1); % the tips
        radii(2:2:end) = 1 + 2*rand(randomStream,Ntips,1); % the inward corners
        points = [radii.*cos(angles) radii.*sin(angles)];
        loops = {[points; points(1,:)]};

    case 'with holes'
        % A rectangle, cut into slices across; each hole is the convex
        % hull of random points inside its own slice, kept 1 from the
        % slice's edges. Holes run clockwise, so each hull is reversed.
        width  = 12 + 8*rand(randomStream);
        height = 8 + 6*rand(randomStream);
        loops = {[0 0; width 0; width height; 0 height; 0 0]};
        Nholes = randi(randomStream,[1 3]);
        for ith_hole = 1:Nholes
            xLeft  = width*(ith_hole-1)/Nholes + 1;
            xRight = width*ith_hole/Nholes - 1;
            points = [xLeft + (xRight-xLeft)*rand(randomStream,6,1), 1 + (height-2)*rand(randomStream,6,1)];
            hullIndices = convhull(points(:,1),points(:,2));
            loops{end+1} = flipud(points(hullIndices,:)); %#ok<AGROW>
        end

    case 'bush'
        % 48 points round a center at increasing angles (so the loop is
        % counter-clockwise). The angle is split into Nlobes equal parts;
        % in each part the distance from the center rises and falls as a
        % squared sine (a rounded lobe), its height set by that lobe's
        % random size, plus a little jitter.
        Nlobes = randi(randomStream,[6 9]);
        Npoints = 48;
        angles = (0:Npoints-1)'*2*pi/Npoints + rand(randomStream)*2*pi/Npoints;
        lobeSizes = 0.5 + rand(randomStream,Nlobes,1);
        lobePhase = angles*Nlobes/(2*pi);
        lobeIndex = mod(floor(lobePhase), Nlobes) + 1;
        radii = 0.6*(1 + 0.9*lobeSizes(lobeIndex).*sin(pi*(lobePhase - floor(lobePhase))).^2 + 0.05*rand(randomStream,Npoints,1));
        points = [radii.*cos(angles) radii.*sin(angles)];
        loops = {[points; points(1,:)]};

    case 'rooms'
        % A row of rooms from left to right, joined by hallways. The outline
        % is built as two chains of points, both from left to right: the
        % lower one and the upper one
        hallHalf = 0.75;               % half the width of every hallway
        lowerChain = zeros(0,2);
        upperChain = zeros(0,2);
        xNow = 0;                      % left wall of the next room
        yNow = 0;                      % middle of its door
        for ith_room = 1:NumRooms
            % The same count of random numbers for every room, so that a
            % longer map starts like a shorter one
            u = rand(randomStream,1,12);
            roomKind = 1 + floor(6*u(1));
            width  = 6 + 5*u(2);
            top    = yNow + 2 + 2.5*u(3);
            bottom = yNow - 2 - 2.5*u(4);
            xEnd   = xNow + width;
            switch roomKind
                case 1 % a rectangle
                    lowerRoom = [xNow bottom; xEnd bottom];
                    upperRoom = [xNow top; xEnd top];
                case 2 % cut corners
                    cornerCut = 0.6 + 0.4*u(5); % leaves at least 0.25 beside a door
                    lowerRoom = [xNow bottom+cornerCut; xNow+cornerCut bottom; xEnd-cornerCut bottom; xEnd bottom+cornerCut];
                    upperRoom = [xNow top-cornerCut; xNow+cornerCut top; xEnd-cornerCut top; xEnd top-cornerCut];
                case 3 % round: a 14-sided room, flat at its doors
                    radius = 3 + 1.2*u(5);
                    doorAngle = asin(hallHalf/radius);
                    angles = linspace(pi-doorAngle, doorAngle, 7)';
                    angles = angles(2:end-1); % the first and last are the doors' own corners
                    xEnd = xNow + 2*radius*cos(doorAngle);
                    upperRoom = [(xNow+xEnd)/2 + radius*cos(angles), yNow + radius*sin(angles)];
                    lowerRoom = [upperRoom(:,1), 2*yNow - upperRoom(:,2)];
                case 4 % six sides, pointed at the top and the bottom
                    xPeak = xNow + width*(0.35 + 0.3*u(5));
                    lowerRoom = [xNow yNow-1.5; xPeak bottom-0.5; xEnd yNow-1.2];
                    upperRoom = [xNow yNow+1.3; xPeak top+0.5; xEnd yNow+1.6];
                otherwise % a rectangle with a side room, up or down
                    xSide    = xNow + width*(0.4 + 0.2*u(5));
                    hallLong = 1.5 + 1.5*u(6);
                    halfWide = 1.3 + 0.8*u(7);
                    deep     = 2.2 + 1.3*u(8);
                    side = [xSide-hallHalf 0; xSide-hallHalf hallLong; xSide-halfWide hallLong; xSide-halfWide hallLong+deep; ...
                        xSide+halfWide hallLong+deep; xSide+halfWide hallLong; xSide+hallHalf hallLong; xSide+hallHalf 0];
                    lowerRoom = [xNow bottom; xEnd bottom];
                    upperRoom = [xNow top; xEnd top];
                    if roomKind==5
                        upperRoom = [xNow top; side + [0 top]; xEnd top];
                    else
                        lowerRoom = [xNow bottom; side.*[1 -1] + [0 bottom]; xEnd bottom];
                    end
            end
            lowerChain = [lowerChain; xNow yNow-hallHalf; lowerRoom; xEnd yNow-hallHalf]; %#ok<AGROW>
            upperChain = [upperChain; xNow yNow+hallHalf; upperRoom; xEnd yNow+hallHalf]; %#ok<AGROW>
            if ith_room==NumRooms
                break
            end

            % The hallway to the next room: straight, or with a bend up or
            % down that brings the map back toward y = 0
            hallLong = 4 + 3*u(9);
            if u(10) < 0.5
                yNext = 5*(u(11) - 0.5);
                if abs(yNext - yNow) > 1.2
                    xBend = xEnd + hallLong*(0.4 + 0.2*u(12));
                    side = hallHalf*sign(yNext - yNow);
                    lowerChain = [lowerChain; xBend+side yNow-hallHalf; xBend+side yNext-hallHalf]; %#ok<AGROW>
                    upperChain = [upperChain; xBend-side yNow+hallHalf; xBend-side yNext+hallHalf]; %#ok<AGROW>
                    yNow = yNext;
                end
            end
            xNow = xEnd + hallLong;
        end
        points = fcn_INTERNAL_removeRepeatsAndStraights([lowerChain; flipud(upperChain)]);
        loops = {[points; points(1,:)]};

    otherwise
        error('VSkel:loadTestShape:unknownRandomKind','Unknown kind of random shape: %s.',randomKind);
end
end % Ends fcn_INTERNAL_makeRandomShape

%% fcn_INTERNAL_growLoops
function grownLoops = fcn_INTERNAL_growLoops(seedLoops, growDistance)
% Grows a shape outward by growDistance: every wall of every loop moves
% outward (away from the inside of the shape) by that distance, and each
% corner goes to where its two moved walls cross (a mitered corner). The
% loops are open, outer loops counter-clockwise and holes clockwise; for
% both, the outward side of a wall is on its right, so one rule serves
% both, and holes get smaller. A corner between two walls in a line moves
% straight out. It is an error if a wall would vanish or turn around, since
% then shrinking would not give the seed back.
grownLoops = cell(size(seedLoops));
for ith_loop = 1:length(seedLoops)
    seedPoints = seedLoops{ith_loop};
    Npoints = length(seedPoints(:,1));
    edgesOut = seedPoints([2:Npoints 1],:) - seedPoints;   % the wall leaving each corner
    edgesIn  = edgesOut([Npoints 1:Npoints-1],:);           % the wall arriving at each corner
    normalsOut = [edgesOut(:,2) -edgesOut(:,1)]./vecnorm(edgesOut,2,2); % right-hand normals
    normalsIn  = [edgesIn(:,2)  -edgesIn(:,1)]./vecnorm(edgesIn,2,2);
    grownPoints = zeros(Npoints,2);
    for ith_point = 1:Npoints
        lineNormals = [normalsIn(ith_point,:); normalsOut(ith_point,:)];
        if abs(det(lineNormals))<1E-12
            % The two walls are in a line: the corner moves straight out
            grownPoints(ith_point,:) = seedPoints(ith_point,:) + growDistance*normalsOut(ith_point,:);
        else
            % Where the two moved walls cross
            lineOffsets = lineNormals*seedPoints(ith_point,:)' + growDistance;
            grownPoints(ith_point,:) = (lineNormals\lineOffsets)';
        end
    end
    grownEdges = grownPoints([2:Npoints 1],:) - grownPoints;
    if any(sum(grownEdges.*edgesOut,2)<=0)
        error('VSkel:loadTestShape:growTooFar','Growing loop %.0f by %g makes a wall vanish.',ith_loop,growDistance);
    end
    grownLoops{ith_loop} = grownPoints;
end
end % Ends fcn_INTERNAL_growLoops

%% fcn_INTERNAL_removeRepeatsAndStraights
function points = fcn_INTERNAL_removeRepeatsAndStraights(points)
% Removes points that repeat the point before them, and points where the
% outline goes straight on (a 180-degree corner). The points are an open
% loop: the last point joins back to the first.
flag_changed = true;
while flag_changed
    flag_changed = false;
    Npoints = length(points(:,1));
    previousPoints = points([Npoints 1:Npoints-1],:);
    nextPoints = points([2:Npoints 1],:);
    isRepeat = all(abs(points - previousPoints)<eps(10),2);
    if any(isRepeat)
        points = points(~isRepeat,:);
        flag_changed = true;
        continue
    end
    crossProducts = (points(:,1)-previousPoints(:,1)).*(nextPoints(:,2)-points(:,2)) - (points(:,2)-previousPoints(:,2)).*(nextPoints(:,1)-points(:,1));
    isStraight = abs(crossProducts)<eps(10);
    if any(isStraight)
        points = points(~isStraight,:);
        flag_changed = true;
    end
end
end % Ends fcn_INTERNAL_removeRepeatsAndStraights

%% fcn_INTERNAL_signedArea
function signedArea = fcn_INTERNAL_signedArea(closedLoop)
% The area inside a closed loop: positive if the loop runs
% counter-clockwise, negative if clockwise (the shoelace formula)
xValues = closedLoop(:,1);
yValues = closedLoop(:,2);
signedArea = 0.5*sum(xValues(1:end-1).*yValues(2:end) - xValues(2:end).*yValues(1:end-1));
end % Ends fcn_INTERNAL_signedArea
