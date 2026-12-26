% script_test_fcn_VSkel_wallHeights.m
% tests fcn_VSkel_wallHeights.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write (VertexSkeleton W061, W062)

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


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

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: When each point of a floor plan is swept
figNum = 10001;
titleString = sprintf('DEMO case: When each point of a floor plan is swept');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The shape's first step, and a grid of points inside the shape
firstStep = fcn_VSkel_findFirstStep(fcn_VSkel_loadTestShape('showcase floor plan'));
[x, y] = meshgrid(0.1:0.2:20, 0.1:0.2:14);
isInside = inpolygon(x, y, firstStep.Loops{1}(:,1), firstStep.Loops{1}(:,2));
points = [x(isInside) y(isInside)];

% The call, exactly as you would type it:
%   firstStep - what fcn_VSkel_findFirstStep gave
%   points    - the points to ask about
%   FigNum    - the figure to plot them in
heights = fcn_VSkel_wallHeights(firstStep, points, FigNum=figNum);

% The cut that sweeps each point, and the wall that does it
[sweptAtCut, sweptByWall] = min(heights,[],2);

% For automatic testing only: check the results. The room's middle, (3,3), is
% swept last, near cut 3
assert(isequal(size(heights), [size(points,1) numel(firstStep.Length)]));
assert(max(sweptAtCut) > 2.8 && max(sweptAtCut) <= 3 && all(sweptAtCut > -1E-12));
assert(all(sweptByWall >= 1));

% Make sure plot opened up
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(figHandle));
assert(~isempty(findobj(figHandle,'Type','scatter')));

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

%% TEST case: An L, worked by hand
figNum = 20001;
titleString = sprintf('TEST case: An L, worked by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% At (4,0.3): 0.3 above the bottom, 0.7 below the top of the arm. At (1.2,3):
% 0.8 from the wall x = 2, 1.2 from the left wall. The arm's top wall never
% gets to (1.2,3), which is above it
firstStep = fcn_VSkel_findFirstStep([0 0; 6 0; 6 1; 2 1; 2 5; 0 5; 0 0]);
heights = fcn_VSkel_wallHeights(firstStep, [4 0.3; 1.2 3]);
assert(max(abs(min(heights,[],2) - [0.3; 0.8])) < 1E-12);
armTop = ismember(firstStep.Start, [6 1], 'rows');
assert(abs(heights(1,armTop) - 0.7) < 1E-12 && isinf(heights(2,armTop)));

% The strips alone
[heights, strips] = fcn_VSkel_wallHeights(firstStep, zeros(0,2));
assert(isequal(size(heights),[0 6]) && numel(strips.Wall)==8 && nnz(isinf(strips.HighCut))==6);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The same as the shape at a cut, on several shapes
figNum = 20002;
titleString = sprintf('TEST case: The same as the shape at a cut, on several shapes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A point is still in the shape at a cut exactly if it is swept later. The
% shapes at a cut come from the skeleton, a separate method
for shapeName = {'drawn horse','showcase warehouse','rooms and hallways','random star'}
    loops = fcn_VSkel_loadTestShape(shapeName{1}, Seed=3);
    [cut_distance, vertexSkeleton, flatCut] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
    storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
    allPoints = vertcat(loops{:});
    randomStream = RandStream('mt19937ar','Seed',1);
    points = min(allPoints) + rand(randomStream,3000,2).*(max(allPoints) - min(allPoints));
    startOutline = fcn_VSkel_shapeAtCut(storedSkeleton, 0, FigNum=-1);
    points = points(inpolygon(points(:,1), points(:,2), startOutline(:,1), startOutline(:,2)),:);
    sweptAtCut = min(fcn_VSkel_wallHeights(fcn_VSkel_findFirstStep(loops), points),[],2);
    for thisCut = [0.2 0.5 0.8]*flatCut
        outline = fcn_VSkel_shapeAtCut(storedSkeleton, thisCut, FigNum=-1);
        isLeft = inpolygon(points(:,1), points(:,2), outline(:,1), outline(:,2));
        assert(isequal(isLeft, sweptAtCut > thisCut), '%s at cut %g', shapeName{1}, thisCut);
    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Wrong inputs are errors
figNum = 20003;
titleString = sprintf('TEST case: Wrong inputs are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

firstStep = fcn_VSkel_findFirstStep([0 0; 2 0; 2 2; 0 2; 0 0]);
badCalls = {@() fcn_VSkel_wallHeights(3, [1 1]), @() fcn_VSkel_wallHeights(firstStep, [1 1 1])};
for ith_call = 1:numel(badCalls)
    errorFound = '';
    try
        badCalls{ith_call}();
    catch errorInfo
        errorFound = errorInfo.identifier;
    end
    assert(strcmp(errorFound,'VSkel:badInput'));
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

firstStep = fcn_VSkel_findFirstStep([0 0; 2 0; 2 2; 0 2; 0 0]);
assert(abs(min(fcn_VSkel_wallHeights(firstStep, [1 0.4], FigNum=[])) - 0.4) < 1E-12);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

firstStep = fcn_VSkel_findFirstStep([0 0; 2 0; 2 2; 0 2; 0 0]);
assert(isequal(fcn_VSkel_wallHeights(firstStep, [1 0.4], FigNum=-1), fcn_VSkel_wallHeights(firstStep, [1 0.4])));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum); close(figNum);

Niterations = 50;
firstStep = fcn_VSkel_findFirstStep(fcn_VSkel_loadTestShape('drawn horse'));
tic;
for ith_test = 1:Niterations
    fcn_VSkel_wallHeights(firstStep, [1 1], FigNum=[]);
end
slow_method = toc;
tic;
for ith_test = 1:Niterations
    fcn_VSkel_wallHeights(firstStep, [1 1], FigNum=-1);
end
fast_method = toc;
fprintf(1,'Average time per call (ms): normal %.3f, fast mode %.3f\n',slow_method*1000/Niterations,fast_method*1000/Niterations);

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

    %% Fails because the points have three columns
    fcn_VSkel_wallHeights(fcn_VSkel_findFirstStep([0 0; 2 0; 2 2; 0 2; 0 0]), [1 1 1]);

end
