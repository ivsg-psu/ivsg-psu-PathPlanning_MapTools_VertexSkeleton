% script_test_fcn_VSkel_findInwardPaths.m
% tests fcn_VSkel_findInwardPaths.m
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

%% DEMO case: Where the inward corners of a floor plan run to
figNum = 10001;
titleString = sprintf('DEMO case: Where the inward corners of a floor plan run to');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The shape, and its first step: how every corner starts to move
loops = fcn_VSkel_loadTestShape('showcase floor plan');
firstStep = fcn_VSkel_findFirstStep(loops);

% The call, exactly as you would type it:
%   firstStep - what fcn_VSkel_findFirstStep gave
%   FigNum    - the figure to plot the paths in
paths = fcn_VSkel_findInwardPaths(firstStep, FigNum=figNum);

% For automatic testing only: check the results. One path per inward corner,
% and none starts later. The two notch tips meet halfway, at (16,4)
assert(numel(paths.WallIn)==8);
assert(all(paths.StartCut==0));
isTip = ismember(paths.Start, [16 3; 16 5], 'rows');
assert(max(abs(paths.End(isTip,:) - [16 4]),[],'all') < 1E-9);
assert(max(abs(paths.Duration(isTip) - 1/sqrt(10))) < 1E-9);

% Make sure plot opened up
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(figHandle));
assert(~isempty(findobj(figHandle,'Type','line')));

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

%% TEST case: A T, worked by hand, whole and up to a cut
figNum = 20001;
titleString = sprintf('TEST case: A T, worked by hand, whole and up to a cut');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The two inward corners, (4,3) and (2,3), move up and toward each other,
% and meet at (3,4) at cut 1
tee = [2 0; 4 0; 4 3; 6 3; 6 5.5; 0 5.5; 0 3; 2 3; 2 0];
[paths, reach, dividers] = fcn_VSkel_findInwardPaths(fcn_VSkel_findFirstStep(tee));
assert(max(abs(paths.End - [3 4]),[],'all') < 1E-12);
assert(max(abs(paths.Duration - 1)) < 1E-12);
assert(numel(reach)==8);

% They leave a straight angle above them, so a divider keeps the pieces convex
assert(size(dividers,1)==1);
assert(max(abs(dividers - [3 4 0 1])) < 1E-9);

% Up to cut 0.4 they have moved by 0.4
paths = fcn_VSkel_findInwardPaths(fcn_VSkel_findFirstStep(tee), LastCut=0.4);
assert(max(abs(sortrows(paths.End) - [2.4 3.4; 3.6 3.4]),[],'all') < 1E-12);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Tips that meet and leave a new inward corner start a new path
figNum = 20002;
titleString = sprintf('TEST case: Tips that meet and leave a new inward corner start a new path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

leaningTips = [0 0; 5.8 0; 5 4; 8.2 0; 12 0; 12 10; 8.2 10; 5 6; 5.8 10; 0 10; 0 0];
paths = fcn_VSkel_findInwardPaths(fcn_VSkel_findFirstStep(leaningTips));
assert(numel(paths.WallIn)==3);
assert(max(abs(paths.Start(3,:) - paths.End(1,:))) < 1E-9);
assert(abs(paths.StartCut(3) - paths.Duration(1)) < 1E-9);
assert(abs(paths.End(3,2) - 5) < 1E-9 && abs(paths.End(3,1)) < 1E-9); % straight on to the left wall

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A convex shape has no paths; wrong inputs are errors
figNum = 20003;
titleString = sprintf('TEST case: A convex shape has no paths; wrong inputs are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

firstStep = fcn_VSkel_findFirstStep([0 0; 2 0; 2 2; 0 2; 0 0]);
[paths, reach, dividers] = fcn_VSkel_findInwardPaths(firstStep);
assert(isempty(paths.WallIn) && isempty(dividers) && isequal(size(paths.End),[0 2]));
assert(isequal(reach(1).Left,[0 0]) && isequal(reach(1).Right,[0 2]));
badCalls = {@() fcn_VSkel_findInwardPaths(3), @() fcn_VSkel_findInwardPaths(firstStep, LastCut=-1)};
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

firstStep = fcn_VSkel_findFirstStep(fcn_VSkel_loadTestShape('drawn horse'));
paths = fcn_VSkel_findInwardPaths(firstStep, FigNum=[]);
assert(numel(paths.WallIn)==29);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

firstStep = fcn_VSkel_findFirstStep(fcn_VSkel_loadTestShape('drawn horse'));
paths = fcn_VSkel_findInwardPaths(firstStep, FigNum=[]);
assert(isequal(paths, fcn_VSkel_findInwardPaths(firstStep, FigNum=-1)));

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
    fcn_VSkel_findInwardPaths(firstStep, FigNum=[]);
end
slow_method = toc;
tic;
for ith_test = 1:Niterations
    fcn_VSkel_findInwardPaths(firstStep, FigNum=-1);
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

%% BUG case: paths that meet exactly on a wall need no divider
figNum = 90001;
titleString = sprintf('BUG case: paths that meet exactly on a wall need no divider');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% In a first draft the divider started on the wall and ran out of the shape
loops = fcn_VSkel_loadTestShape('random right-angled', Seed=4);
decomposition = fcn_VSkel_decomposeToConvex(loops);
assert(~isempty(decomposition.Pieces));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Fail conditions
if 1==0

    %% Fails because the first step was not found first
    fcn_VSkel_findInwardPaths([0 0; 2 0; 2 2; 0 2; 0 0]);

end
