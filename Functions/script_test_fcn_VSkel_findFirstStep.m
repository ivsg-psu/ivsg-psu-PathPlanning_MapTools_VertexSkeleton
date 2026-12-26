% script_test_fcn_VSkel_findFirstStep.m
% tests fcn_VSkel_findFirstStep.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write (VertexSkeleton W062, Q207)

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

%% DEMO case: Which corners of a floor plan point inward, and where they go first
figNum = 10001;
titleString = sprintf('DEMO case: Which corners of a floor plan point inward, and where they go first');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The shape: a closed loop, or a cell array of them
loops = fcn_VSkel_loadTestShape('showcase floor plan');

% The call, exactly as you would type it:
%   loops  - the shape
%   FigNum - the figure to plot the corners' first moves in
firstStep = fcn_VSkel_findFirstStep(loops, FigNum=figNum);

% The inward corners, and how each moves for a cut of 1
inwardCorners = firstStep.End(firstStep.IsInward,:);
inwardMoves   = firstStep.CornerVelocity(firstStep.IsInward,:);

% For automatic testing only: check the results
assert(isstruct(firstStep) && isscalar(firstStep));
assert(isequal(size(inwardCorners), [8 2]) && isequal(size(inwardMoves), [8 2]));
assert(islogical(firstStep.IsInward));
assert(firstStep.Size==20);

% The two notch tips, (16,3) and (16,5), move straight at each other at sqrt(10)
isTip = ismember(inwardCorners, [16 3; 16 5], 'rows');
assert(max(abs(sortrows(inwardMoves(isTip,:)) - [0 -sqrt(10); 0 sqrt(10)]),[],'all') < 1E-12);

% Make sure plot opened up
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(figHandle));
assert(~isempty(findobj(figHandle,'Type','quiver')));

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

firstStep = fcn_VSkel_findFirstStep([0 0; 6 0; 6 1; 2 1; 2 5; 0 5; 0 0]);
[~, order] = ismember([0 0; 6 0; 6 1; 2 1; 2 5; 0 5], firstStep.End, 'rows');
assert(isequal(firstStep.IsInward(order), logical([0;0;0;1;0;0])));
assert(max(abs(firstStep.CornerVelocity(order,:) - [1 1; -1 1; -1 -1; -1 -1; -1 -1; 1 -1]),[],'all') < 1E-12);
assert(max(abs(sum(firstStep.Normal.*firstStep.Direction,2))) < 1E-12);
assert(isequal(firstStep.Start(firstStep.Next,:), firstStep.End));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The same first moves as the whole skeleton gives, holes included
figNum = 20002;
titleString = sprintf('TEST case: The same first moves as the whole skeleton gives, holes included');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

for shapeName = {'goofy polytope','showcase warehouse','drawn horse','single bush'}
    loops = fcn_VSkel_loadTestShape(shapeName{1});
    firstStep = fcn_VSkel_findFirstStep(loops);
    [~, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
    firstPolytope = vertexSkeleton(1).polytope(1);
    [isFound, rows] = ismember(firstPolytope.Vertices, firstStep.End, 'rows');
    assert(all(isFound) && numel(rows)==numel(firstStep.Length));
    assert(max(abs(firstStep.CornerVelocity(rows,:) - firstPolytope.vector_direction_of_unit_cut),[],'all') < 1E-9);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A point has no walls; a wrong input is an error
figNum = 20003;
titleString = sprintf('TEST case: A point has no walls; a wrong input is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

firstStep = fcn_VSkel_findFirstStep([3 4; 3 4]);
assert(isempty(firstStep.Length) && firstStep.Size==0);
errorFound = '';
try
    fcn_VSkel_findFirstStep([0 0 0; 1 0 0; 0 1 0; 0 0 0]);
catch errorInfo
    errorFound = errorInfo.identifier;
end
assert(strcmp(errorFound,'VSkel:badInput'));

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

loops = fcn_VSkel_loadTestShape('drawn horse');
firstStep = fcn_VSkel_findFirstStep(loops, FigNum=[]);
assert(numel(firstStep.Length)==49); % 50 points, one of them on a straight wall

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

loops = fcn_VSkel_loadTestShape('drawn horse');
firstStep = fcn_VSkel_findFirstStep(loops, FigNum=[]);
assert(isequal(firstStep, fcn_VSkel_findFirstStep(loops, FigNum=-1)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum); close(figNum);

Niterations = 50;
loops = fcn_VSkel_loadTestShape('drawn horse');
tic;
for ith_test = 1:Niterations
    fcn_VSkel_findFirstStep(loops, FigNum=[]);
end
slow_method = toc;
tic;
for ith_test = 1:Niterations
    fcn_VSkel_findFirstStep(loops, FigNum=-1);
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

    %% Fails because the loop has three columns
    fcn_VSkel_findFirstStep([0 0 0; 1 0 0; 0 1 0; 0 0 0]);

end
