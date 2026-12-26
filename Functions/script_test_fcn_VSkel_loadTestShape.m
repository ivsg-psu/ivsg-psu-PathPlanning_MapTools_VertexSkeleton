% script_test_fcn_VSkel_loadTestShape.m
% tests fcn_VSkel_loadTestShape.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the code (VertexSkeleton W010, D017, D018)
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - 'random bush' checked with the other random shapes (W025)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST case 20009 for error lines no test ran (coverage,
%   % VertexSkeleton W014): wrong inputs are errors with their own
%   % identifiers

% TO-DO:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu
% - when holes are supported, run the skeleton on the shapes with holes
%   % too in TEST case 20007, and assert on the hand-worked cuts


%% Set up the workspace
close all

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1
%
% Each DEMO case is written to be copied: the call is on its own line,
% exactly as a person would type it, with a comment explaining each input.
% Anything only the test needs is marked "For automatic testing only".
% Checks that need captured output (evalc) or hidden setup go in the TEST
% cases below, never here.

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: Load and plot the ring, a rectangle with a hole
figNum = 10001;
titleString = sprintf('DEMO case: Load and plot the ring, a rectangle with a hole');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The call, exactly as you would type it:
%   'ring'  - the name of the shape (fcn_VSkel_loadTestShape('list') gives all names)
%   FigNum  - the figure to plot it in
[vertices, shapeInfo] = fcn_VSkel_loadTestShape('ring', FigNum=figNum);

% For automatic testing only: check the results
% Check variable types and sizes: two closed loops, the outline and the hole
assert(iscell(vertices));
assert(isequal(size(vertices),[1 2]));
assert(isstruct(shapeInfo));
assert(isequal(vertices{1}(1,:),vertices{1}(end,:)));
assert(isequal(vertices{2}(1,:),vertices{2}(end,:)));

% Check variable values: the cuts worked out by hand in the holes design
assert(strcmp(shapeInfo.Name,'ring'));
assert(shapeInfo.HasHoles);
assert(isequal(shapeInfo.ExpectedCuts,[0; 0.5; 2; 2.5]));

% Make sure plot opened up: this case's figure has axes in it. (Do not
% check gcf: in hidden runs MATLAB can make an earlier figure current.)
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: Load and plot the showcase floor plan
figNum = 10002;
titleString = sprintf('DEMO case: Load and plot the showcase floor plan');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% A shape that goes through many events as it shrinks: two tips meeting,
% a corridor and a wing becoming lines, a corner vanishing, and pieces
% finishing at different cuts. The call, exactly as you would type it:
%   'showcase floor plan' - the name of the shape
%   FigNum                - the figure to plot it in
[vertices, shapeInfo] = fcn_VSkel_loadTestShape('showcase floor plan', FigNum=figNum);

% For automatic testing only: check the results
assert(isequal(size(vertices),[1 1]));
assert(~shapeInfo.HasHoles);
assert(length(shapeInfo.ExpectedCuts)==12);
assert(length(shapeInfo.Event)>=5);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: A random star made from a seed
figNum = 10003;
titleString = sprintf('DEMO case: A random star made from a seed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The call, exactly as you would type it:
%   'random star' - a random star with sharp tips
%   Seed          - the seed: the same seed gives the same star every time
%   FigNum        - the figure to plot it in
vertices = fcn_VSkel_loadTestShape('random star', Seed=7, FigNum=figNum);

% For automatic testing only: check the results
assert(isequal(size(vertices),[1 1]));
assert(length(vertices{1}(:,1))>=11); % at least 5 tips and 5 inward corners, closed

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


%% Check assertions for basic path operations and function testing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                              _   _
%      /\                     | | (_)
%     /  \   ___ ___  ___ _ __| |_ _  ___  _ __  ___
%    / /\ \ / __/ __|/ _ \ '__| __| |/ _ \| '_ \/ __|
%   / ____ \\__ \__ \  __/ |  | |_| | (_) | | | \__ \
%  /_/    \_\___/___/\___|_|   \__|_|\___/|_| |_|___/
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Assertions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST cases\n');

%% TEST case: The list of names, and an entry for every catalogue event
figNum = 20001;
titleString = sprintf('TEST case: The list of names, and an entry for every catalogue event');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[shapeNames, shapeInfo] = fcn_VSkel_loadTestShape('list');

% A column of unique names, with one information entry each, in order
assert(iscell(shapeNames) && all(cellfun(@ischar,shapeNames)));
assert(size(shapeNames,2)==1);
assert(length(unique(lower(shapeNames)))==length(shapeNames));
assert(isequal(size(shapeInfo),size(shapeNames)));
assert(isequal({shapeInfo.Name}',shapeNames));
assert(isequal(fieldnames(shapeInfo)',{'Name','Description','Event','CodeReached','ExpectedCuts','ExpectedFirstCut','HasHoles','IsCleanupCase','BreaksDirectionRule'}));

% Every entry says what it is for
for ith_shape = 1:length(shapeNames)
    assert(~isempty(shapeInfo(ith_shape).Description), 'Shape "%s" has no Description', shapeNames{ith_shape});
    assert(~isempty(shapeInfo(ith_shape).CodeReached), 'Shape "%s" has no CodeReached', shapeNames{ith_shape});
    theseEvents = shapeInfo(ith_shape).Event;
    assert(~isempty(theseEvents) && all(ismember(theseEvents,1:11)), 'Shape "%s" has a bad Event list', shapeNames{ith_shape});
end

% Every catalogue event (1 to 11) has at least one shape whose main
% event it is
mainEvents = arrayfun(@(x) x.Event(1), shapeInfo);
assert(all(ismember(1:11, mainEvents)));

% The shapes the design asks for by name are there
requiredNames = {'ring','regular hexagon','two equal rooms','cutaway','cut-through','hole outside', ...
    'overlapping holes','random convex','random right-angled','random star','random with holes', ...
    'showcase floor plan','showcase warehouse','showcase cleanup'};
assert(all(ismember(requiredNames, shapeNames)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Every name loads, as a row of closed loops
figNum = 20002;
titleString = sprintf('TEST case: Every name loads, as a row of closed loops');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

shapeNames = fcn_VSkel_loadTestShape('list');
for ith_shape = 1:length(shapeNames)
    [vertices, shapeInfo] = fcn_VSkel_loadTestShape(shapeNames{ith_shape});
    assert(iscell(vertices) && size(vertices,1)==1 && ~isempty(vertices), 'Shape "%s" is not a row of loops', shapeNames{ith_shape});
    assert(strcmp(shapeInfo.Name,shapeNames{ith_shape}));
    for ith_loop = 1:length(vertices)
        thisLoop = vertices{ith_loop};
        assert(isnumeric(thisLoop) && size(thisLoop,2)==2 && size(thisLoop,1)>=2, 'Shape "%s", loop %.0f is not N x 2', shapeNames{ith_shape}, ith_loop);
        assert(all(isfinite(thisLoop(:))), 'Shape "%s", loop %.0f has a NaN or Inf', shapeNames{ith_shape}, ith_loop);
        assert(isequal(thisLoop(1,:),thisLoop(end,:)), 'Shape "%s", loop %.0f is not closed', shapeNames{ith_shape}, ith_loop);
    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Outer loops counter-clockwise, holes clockwise, HasHoles right
figNum = 20003;
titleString = sprintf('TEST case: Outer loops counter-clockwise, holes clockwise, HasHoles right');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

shapeNames = fcn_VSkel_loadTestShape('list');
for ith_shape = 1:length(shapeNames)
    [vertices, shapeInfo] = fcn_VSkel_loadTestShape(shapeNames{ith_shape});
    loopDirections = fcn_INTERNAL_loopDirections(vertices); % +1 ccw, -1 cw, 0 no area

    if shapeInfo.BreaksDirectionRule
        % A wrongly given loop on purpose: it runs clockwise, but it is
        % not a hole
        assert(any(loopDirections==-1) && ~shapeInfo.HasHoles, 'Shape "%s"', shapeNames{ith_shape});
        continue
    end

    % The first loop is an outer loop (or a point or line); a clockwise
    % loop is a hole, and HasHoles says so
    assert(loopDirections(1)>=0, 'Shape "%s": the first loop runs clockwise', shapeNames{ith_shape});
    assert(shapeInfo.HasHoles==any(loopDirections==-1), 'Shape "%s": HasHoles does not match the loops', shapeNames{ith_shape});

    % Unless it is a clean-up case, each hole lies wholly inside an outer
    % loop and does not touch it
    if shapeInfo.HasHoles && ~shapeInfo.IsCleanupCase
        outerLoops = vertices(loopDirections==1);
        holes = vertices(loopDirections==-1);
        for ith_hole = 1:length(holes)
            isInsideOne = false;
            for ith_outer = 1:length(outerLoops)
                [isIn, isOn] = inpolygon(holes{ith_hole}(:,1),holes{ith_hole}(:,2),outerLoops{ith_outer}(:,1),outerLoops{ith_outer}(:,2));
                isInsideOne = isInsideOne || all(isIn & ~isOn);
            end
            assert(isInsideOne, 'Shape "%s": hole %.0f is not wholly inside an outer loop', shapeNames{ith_shape}, ith_hole);
        end
    end

    % The clean-up cases all have holes
    if shapeInfo.IsCleanupCase
        assert(shapeInfo.HasHoles);
    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Random shapes repeat for one seed and differ between seeds
figNum = 20004;
titleString = sprintf('TEST case: Random shapes repeat for one seed and differ between seeds');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

randomNames = {'random convex','random right-angled','random star','random with holes','random bush','rooms and hallways'};

% MATLAB's own random numbers must not be changed by the function
rngBefore = rng;
for ith_name = 1:length(randomNames)
    firstTry  = fcn_VSkel_loadTestShape(randomNames{ith_name}, Seed=5);
    secondTry = fcn_VSkel_loadTestShape(randomNames{ith_name}, Seed=5);
    otherSeed = fcn_VSkel_loadTestShape(randomNames{ith_name}, Seed=6);
    defaultSeed = fcn_VSkel_loadTestShape(randomNames{ith_name});
    seedOne = fcn_VSkel_loadTestShape(randomNames{ith_name}, Seed=1);
    assert(isequal(firstTry,secondTry), '"%s": the same seed gave different shapes', randomNames{ith_name});
    assert(~isequal(firstTry,otherSeed), '"%s": two seeds gave the same shape', randomNames{ith_name});
    assert(isequal(defaultSeed,seedOne), '"%s": the default seed is not 1', randomNames{ith_name});
end
assert(isequal(rng,rngBefore));

% Each kind keeps its promise over many seeds
for seed = 1:25
    % Convex: every corner turns left
    vertices = fcn_VSkel_loadTestShape('random convex', Seed=seed);
    assert(isscalar(vertices));
    turns = fcn_INTERNAL_cornerTurns(vertices{1});
    assert(all(turns>0), 'random convex, seed %.0f, is not convex', seed);

    % Right-angled: every edge straight across or straight up, no two
    % edges in a line, outline counter-clockwise
    vertices = fcn_VSkel_loadTestShape('random right-angled', Seed=seed);
    edgeVectors = diff(vertices{1});
    assert(all(edgeVectors(:,1)==0 | edgeVectors(:,2)==0), 'random right-angled, seed %.0f, has a slanted edge', seed);
    assert(all(fcn_INTERNAL_cornerTurns(vertices{1})~=0), 'random right-angled, seed %.0f, has edges in a line', seed);
    assert(fcn_INTERNAL_loopDirections(vertices)==1);

    % Star: counter-clockwise, at least 5 tips
    vertices = fcn_VSkel_loadTestShape('random star', Seed=seed);
    assert(fcn_INTERNAL_loopDirections(vertices)==1);
    assert(length(vertices{1}(:,1))>=11);

    % With holes: an outline and 1 to 3 holes, each wholly inside and
    % not inside any other hole
    vertices = fcn_VSkel_loadTestShape('random with holes', Seed=seed);
    loopDirections = fcn_INTERNAL_loopDirections(vertices);
    assert(loopDirections(1)==1 && all(loopDirections(2:end)==-1) && length(vertices)>=2 && length(vertices)<=4);
    for ith_hole = 2:length(vertices)
        [isIn, isOn] = inpolygon(vertices{ith_hole}(:,1),vertices{ith_hole}(:,2),vertices{1}(:,1),vertices{1}(:,2));
        assert(all(isIn & ~isOn));
        for jth_hole = setdiff(2:length(vertices),ith_hole)
            assert(~any(inpolygon(vertices{ith_hole}(:,1),vertices{ith_hole}(:,2),vertices{jth_hole}(:,1),vertices{jth_hole}(:,2))));
        end
    end

    % Bush: counter-clockwise, 48 corners, every corner 0.6 to 1.44 m from
    % the center (the largest: 0.6*(1 + 0.9*1.5 + 0.05) = 1.44)
    vertices = fcn_VSkel_loadTestShape('random bush', Seed=seed);
    assert(isscalar(vertices) && fcn_INTERNAL_loopDirections(vertices)==1);
    assert(size(vertices{1},1)==49, 'random bush, seed %.0f, does not have 48 corners', seed);
    distances = sqrt(sum(vertices{1}.^2,2));
    assert(all(distances>=0.6 & distances<=1.44), 'random bush, seed %.0f, is out of its size range', seed);

    % Rooms and hallways: one outline, counter-clockwise, that does not
    % cross itself, much longer in x than in y, with no very short wall
    vertices = fcn_VSkel_loadTestShape('rooms and hallways', Seed=seed, NumRooms=8);
    assert(isscalar(vertices) && fcn_INTERNAL_loopDirections(vertices)==1);
    assert(issimplified(polyshape(vertices{1}(1:end-1,:), 'Simplify', false)), 'rooms and hallways, seed %.0f, crosses itself', seed);
    extents = max(vertices{1}) - min(vertices{1});
    assert(extents(1) > 3*extents(2));
    assert(min(vecnorm(diff(vertices{1}),2,2)) > 0.15, 'rooms and hallways, seed %.0f, has a very short wall', seed);
end

% A longer map starts like a shorter one, and has more corners
shortMap = fcn_VSkel_loadTestShape('rooms and hallways', Seed=2, NumRooms=3);
longMap  = fcn_VSkel_loadTestShape('rooms and hallways', Seed=2, NumRooms=9);
assert(isequal(shortMap{1}(1:5,:), longMap{1}(1:5,:)) && size(longMap{1},1) > 2*size(shortMap{1},1));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Hand-worked cuts and the other fields have the right form
figNum = 20005;
titleString = sprintf('TEST case: Hand-worked cuts and the other fields have the right form');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[shapeNames, shapeInfo] = fcn_VSkel_loadTestShape('list');
for ith_shape = 1:length(shapeNames)
    thisInfo = shapeInfo(ith_shape);

    % ExpectedCuts: empty, or a column that starts at 0 and goes up
    expectedCuts = thisInfo.ExpectedCuts;
    if ~isempty(expectedCuts)
        assert(size(expectedCuts,2)==1 && expectedCuts(1)==0 && all(diff(expectedCuts)>0), 'Shape "%s": bad ExpectedCuts', shapeNames{ith_shape});
    end

    % ExpectedFirstCut: empty, or one cut above 0, equal to the second
    % expected cut when those are known
    firstCut = thisInfo.ExpectedFirstCut;
    if ~isempty(firstCut)
        assert(isscalar(firstCut) && firstCut>0, 'Shape "%s": bad ExpectedFirstCut', shapeNames{ith_shape});
    end
    if length(expectedCuts)>=2
        assert(firstCut==expectedCuts(2), 'Shape "%s": ExpectedFirstCut is not ExpectedCuts(2)', shapeNames{ith_shape});
    end

    % The flags are true or false
    assert(islogical(thisInfo.HasHoles) && isscalar(thisInfo.HasHoles));
    assert(islogical(thisInfo.IsCleanupCase) && isscalar(thisInfo.IsCleanupCase));
    assert(islogical(thisInfo.BreaksDirectionRule) && isscalar(thisInfo.BreaksDirectionRule));
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Names in any case, as char or string; points, lines, one loop
figNum = 20006;
titleString = sprintf('TEST case: Names in any case, as char or string; points, lines, one loop');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Upper case and string input give the same shape
verticesChar   = fcn_VSkel_loadTestShape('ring');
verticesUpper  = fcn_VSkel_loadTestShape('RING');
verticesString = fcn_VSkel_loadTestShape("ring");
assert(isequal(verticesChar,verticesUpper,verticesString));

% A shape of one loop is still a 1 x 1 cell
vertices = fcn_VSkel_loadTestShape('square');
assert(isequal(size(vertices),[1 1]));
assert(isequal(vertices{1},[0 0; 10 0; 10 10; 0 10; 0 0]));

% A single point and a single line, in their closed-loop forms
vertices = fcn_VSkel_loadTestShape('single point');
assert(isequal(vertices{1},[3 4; 3 4]));
vertices = fcn_VSkel_loadTestShape('single line');
assert(isequal(vertices{1},[0 0; 2 0; 0 0]));

% The ring of the design: outline and hole
vertices = fcn_VSkel_loadTestShape('ring');
assert(isequal(vertices{1},[0 0; 10 0; 10 5; 0 5; 0 0]));
assert(isequal(vertices{2},[4 1; 4 4; 6 4; 6 1; 4 1]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Which shapes the skeleton handles today (listed, not asserted)
figNum = 20007;
titleString = sprintf('TEST case: Which shapes the skeleton handles today (listed, not asserted)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The shapes without holes, and not clean-up cases, go through
% fcn_VSkel_polytopeFindVertexSkeleton. Shapes it cannot do yet are
% listed, with cuts that differ from the hand-worked ones; nothing here
% fails the test, since finding these is what the shapes are for.
fprintf(1,'Running the skeleton on each shape without holes (a few seconds)...\n');
[shapeNames, shapeInfo] = fcn_VSkel_loadTestShape('list');
Nerrors = 0;
Ndiffer = 0;
for ith_shape = 1:length(shapeNames)
    if shapeInfo(ith_shape).HasHoles || shapeInfo(ith_shape).IsCleanupCase
        continue
    end
    vertices = fcn_VSkel_loadTestShape(shapeNames{ith_shape});
    [cutDistances, errorMessage, lastWarningText] = fcn_INTERNAL_runSkeleton(vertices);
    expectedCuts = shapeInfo(ith_shape).ExpectedCuts;
    if ~isempty(errorMessage)
        Nerrors = Nerrors + 1;
        fprintf(1,'   ERRORS:  %-32s %s\n',shapeNames{ith_shape},errorMessage);
    elseif ~isempty(expectedCuts) && (length(cutDistances)~=length(expectedCuts) || max(abs(cutDistances(:)-expectedCuts))>1E-9*max(1,max(expectedCuts)))
        Ndiffer = Ndiffer + 1;
        fprintf(1,'   DIFFERS: %-32s got %s, worked out by hand %s\n',shapeNames{ith_shape},mat2str(cutDistances',10),mat2str(expectedCuts',10));
    elseif isempty(expectedCuts) && ~isempty(shapeInfo(ith_shape).ExpectedFirstCut) && ...
            (length(cutDistances)<2 || abs(cutDistances(2)-shapeInfo(ith_shape).ExpectedFirstCut)>1E-9*max(1,shapeInfo(ith_shape).ExpectedFirstCut))
        Ndiffer = Ndiffer + 1;
        fprintf(1,'   DIFFERS: %-32s first cut %s, worked out by hand %s\n',shapeNames{ith_shape},mat2str(cutDistances(min(2,end)),10),mat2str(shapeInfo(ith_shape).ExpectedFirstCut,10));
    end
    if ~isempty(lastWarningText)
        fprintf(1,'   (%s also warned; the last message: %s)\n',shapeNames{ith_shape},lastWarningText);
    end
end
fprintf(1,'Shapes that error: %.0f; shapes whose cuts differ from the hand-worked ones: %.0f\n',Nerrors,Ndiffer);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The plot draws holes in another color, titled with the name
figNum = 20008;
titleString = sprintf('TEST case: The plot draws holes in another color, titled with the name');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

fcn_VSkel_loadTestShape('two holes', FigNum=figNum);

% Find this figure by its number (not gcf, which can move in hidden runs)
fh = findall(groot,'Type','figure','Number',figNum);
assert(isscalar(fh));
axesHandle = findobj(fh,'Type','axes');
assert(strcmp(get(get(axesHandle,'Title'),'String'),'two holes'));

% Three loops: one outer, two holes; the holes share a color that the
% outer loop does not have
lineHandles = findobj(axesHandle,'Type','line');
assert(length(lineHandles)==3);
lineColors = unique(cell2mat(get(lineHandles,'Color')),'rows');
assert(length(lineColors(:,1))==2);

%% TEST case: Wrong inputs are errors with their own identifiers
% (VertexSkeleton W014: the checks no case reached)
figNum = 20009;
titleString = sprintf('TEST case: Wrong inputs are errors with their own identifiers');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Each case: the whole argument list, and the error identifier expected
badCases = {
    {5},                                  'VSkel:loadTestShape:badName';      % not text
    {'ring', 'Seed', -1},                 'VSkel:loadTestShape:badSeed';      % below 0
    {'ring', 'NumRooms', 0},              'VSkel:loadTestShape:badNumRooms';  % below 1
    {'ring', 'FigNum', 0.5},              'VSkel:loadTestShape:badFigNum';    % not a whole number
    {'no such shape'},                    'VSkel:loadTestShape:unknownName'};
for ith_case = 1:size(badCases,1)
    flag_errored = false;
    try
        fcn_VSkel_loadTestShape(badCases{ith_case,1}{:});
    catch ME
        flag_errored = true;
        assert(strcmp(ME.identifier, badCases{ith_case,2}));
    end
    assert(flag_errored);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);
figure(figNum); close(figNum);

[vertices, shapeInfo] = fcn_VSkel_loadTestShape('two rooms', FigNum=[]);

assert(isequal(size(vertices),[1 1]));
assert(isequal(shapeInfo.ExpectedCuts,[0; 0.5; 2; 3]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

[vertices, shapeInfo] = fcn_VSkel_loadTestShape('two rooms', FigNum=-1);
[verticesNormal, shapeInfoNormal] = fcn_VSkel_loadTestShape('two rooms');
assert(isequal(vertices,verticesNormal));
assert(isequal(shapeInfo,shapeInfoNormal));

% Random shapes are the same in fast mode too
assert(isequal(fcn_VSkel_loadTestShape('random star', Seed=3, FigNum=-1), fcn_VSkel_loadTestShape('random star', Seed=3)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 20;
shapeNames = fcn_VSkel_loadTestShape('list');

tic;
for ith_test = 1:Niterations
    for ith_shape = 1:length(shapeNames)
        [vertices, shapeInfo] = fcn_VSkel_loadTestShape(shapeNames{ith_shape}, FigNum=[]);
    end
end
slow_method = toc;

tic;
for ith_test = 1:Niterations
    for ith_shape = 1:length(shapeNames)
        [vertices, shapeInfo] = fcn_VSkel_loadTestShape(shapeNames{ith_shape}, FigNum=-1);
    end
end
fast_method = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% Plot results as bar chart
figure(373737);
clf;
hold on;
barLabels = {'Normal mode','Fast mode (FigNum=-1)'};
X = categorical(barLabels);
X = reordercats(X,barLabels); % Forces bars to appear in this exact order, not alphabetized
Y = [slow_method fast_method]*1000/(Niterations*length(shapeNames));
bar(X,Y)
ylabel('Execution time (Milliseconds)')
fprintf(1,'Average time per call (ms): normal %.3f, fast mode %.3f\n',Y(1),Y(2));


%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

% close all;

%% BUG
% (none yet)

%% Fail conditions
if 1==0

    %% Fails because there is no shape of this name
    fcn_VSkel_loadTestShape('no such shape');

    %% Fails because the name is not text
    fcn_VSkel_loadTestShape(3);

    %% Fails because the seed is negative
    fcn_VSkel_loadTestShape('random star', Seed=-1);

    %% Fails because the option name is misspelled
    fcn_VSkel_loadTestShape('ring', Sead=2);

end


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

%% fcn_INTERNAL_loopDirections
function loopDirections = fcn_INTERNAL_loopDirections(vertices)
% For each closed loop: +1 if it runs counter-clockwise, -1 if clockwise,
% 0 if it has no area (a point or a line). The area is compared with the
% loop's size, so that very small and very large shapes are judged alike.
loopDirections = zeros(1,length(vertices));
for ith_loop = 1:length(vertices)
    thisLoop = vertices{ith_loop};
    signedArea = 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
    loopSize = max(max(thisLoop,[],1) - min(thisLoop,[],1));
    if abs(signedArea) > 1E-9*loopSize^2
        loopDirections(ith_loop) = sign(signedArea);
    end
end
end % Ends fcn_INTERNAL_loopDirections

%% fcn_INTERNAL_cornerTurns
function turns = fcn_INTERNAL_cornerTurns(closedLoop)
% For each corner of a closed loop, the cross product of the edge into it
% and the edge out of it: positive for a left turn, negative for a right
% turn, 0 where the outline goes straight on
openLoop = closedLoop(1:end-1,:);
edgesIn  = openLoop - openLoop([end 1:end-1],:);
edgesOut = openLoop([2:end 1],:) - openLoop;
turns = edgesIn(:,1).*edgesOut(:,2) - edgesIn(:,2).*edgesOut(:,1);
end % Ends fcn_INTERNAL_cornerTurns

%% fcn_INTERNAL_runSkeleton
function [cutDistances, errorMessage, lastWarningText] = fcn_INTERNAL_runSkeleton(vertices)
% Runs the vertex skeleton on a shape in fast mode, catching any error.
% Warnings are switched off while it runs and the last one is returned,
% so that they are listed here instead of being printed. One loop is
% given as a matrix, several as a cell array.
cutDistances = [];
errorMessage = '';
if isscalar(vertices)
    skeletonInput = vertices{1};
else
    skeletonInput = vertices;
end
oldWarningState = warning('off','all');
lastwarn('');
try
    cutDistances = fcn_VSkel_polytopeFindVertexSkeleton(skeletonInput, FigNum=-1);
catch errorCaught
    errorMessage = errorCaught.message;
end
lastWarningText = lastwarn;
warning(oldWarningState);
end % Ends fcn_INTERNAL_runSkeleton
