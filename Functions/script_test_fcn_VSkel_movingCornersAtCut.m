% script_test_fcn_VSkel_movingCornersAtCut.m
% tests fcn_VSkel_movingCornersAtCut.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write (VertexSkeleton W068, Q224)

% TO-DO:
%
% (none)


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

%% DEMO case: A map of rooms and hallways, every wall moved in by 0.3
figNum = 10001;
titleString = sprintf('DEMO case: A map of rooms and hallways, every wall moved in by 0.3');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The map, and its list of moving corners: found once, used for any cut
loops = fcn_VSkel_loadTestShape('rooms and hallways', Seed=1, NumRooms=12);
movingCorners = fcn_VSkel_movingCornersFromLoops(loops);

% The call, exactly as you would type it:
%   movingCorners - what fcn_VSkel_movingCornersFromLoops gave
%   0.3           - the cut: how far every wall has moved inward
%   FigNum        - the figure to plot the outline in
outlinePoints = fcn_VSkel_movingCornersAtCut(movingCorners, 0.3, FigNum=figNum);

% For automatic testing only: check the results
assert(size(outlinePoints,2)==2 && all(isnan(outlinePoints(end,:))));
assert(fcn_INTERNAL_areaOf(outlinePoints) < fcn_INTERNAL_areaOf(fcn_VSkel_movingCornersAtCut(movingCorners, 0)));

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

%% TEST case: A square and a rectangle, worked by hand
figNum = 20001;
titleString = sprintf('TEST case: A square and a rectangle, worked by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The square at 0.5: from (0.5,0.5) to (1.5,1.5), counter-clockwise. Nothing
% is left at 1, nor past it
movingCorners = fcn_VSkel_movingCornersFromLoops([0 0; 2 0; 2 2; 0 2; 0 0]);
outlinePoints = fcn_VSkel_movingCornersAtCut(movingCorners, 0.5);
assert(isequal(size(outlinePoints),[6 2]) && isequal(outlinePoints(1,:),outlinePoints(5,:)));
assert(max(abs(sortrows(outlinePoints(1:4,:)) - [0.5 0.5; 0.5 1.5; 1.5 0.5; 1.5 1.5]),[],'all') < 1E-9);
assert(abs(fcn_INTERNAL_areaOf(outlinePoints) - 1) < 1E-9);
assert(isequal(fcn_VSkel_movingCornersAtCut(movingCorners, 1), zeros(0,2)));
assert(isequal(fcn_VSkel_movingCornersAtCut(movingCorners, 7), zeros(0,2)));

% The 4 x 2 rectangle at 1.5: its segment, there and back, half as long
movingCorners = fcn_VSkel_movingCornersFromLoops([0 0; 4 0; 4 2; 0 2; 0 0]);
outlinePoints = fcn_VSkel_movingCornersAtCut(movingCorners, 1.5);
assert(isequal(size(outlinePoints),[4 2]));
assert(max(abs(sortrows(outlinePoints(1:2,:)) - [1.5 1; 2.5 1]),[],'all') < 1E-9);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The same shapes as the stored skeleton's, for every test shape
figNum = 20002;
titleString = sprintf('TEST case: The same shapes as the stored skeleton''s, for every test shape');
fprintf(1,'Figure %.0f: %s (about 5 s)\n',figNum, titleString);
figure(figNum); close(figNum);

% Two separate methods: at cuts between events, and exactly at events. The
% area must be the same, and every corner must be on the other's outline
shapeNames = fcn_VSkel_loadTestShape('list');
warningState = warning('off','all'); % some shapes are cleaned up, with a warning
Ncompared = 0;
for ith_shape = 1:numel(shapeNames)
    if any(strcmp(shapeNames{ith_shape}, {'single point','single line'}))
        continue
    end
    loops = fcn_VSkel_loadTestShape(shapeNames{ith_shape}, Seed=1);
    [cut_distance, vertexSkeleton, flatCut] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
    storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
    movingCorners = fcn_VSkel_movingCornersFromLoops(loops, FigNum=-1);
    someEvents = cut_distance(cut_distance<flatCut);
    someEvents = someEvents(unique(round(linspace(1,numel(someEvents),4))));
    for thisCut = [flatCut*[0.03 0.21 0.5 0.77 0.96] someEvents']
        outlineStored = fcn_VSkel_shapeAtCut(storedSkeleton, thisCut, FigNum=-1);
        outlineHere = fcn_VSkel_movingCornersAtCut(movingCorners, thisCut, FigNum=-1);
        areaDifference = abs(fcn_INTERNAL_areaOf(outlineHere) - fcn_INTERNAL_areaOf(outlineStored))/movingCorners.Size^2;
        assert(areaDifference < 1E-8, '%s at a cut of %g: the areas differ by %g of the size squared', shapeNames{ith_shape}, thisCut, areaDifference);
        farthest = fcn_INTERNAL_farthest(outlineHere, outlineStored)/movingCorners.Size;
        assert(farthest < 1E-7, '%s at a cut of %g: a corner is %g of the size off the outline', shapeNames{ith_shape}, thisCut, farthest);
        Ncompared = Ncompared + 1;
    end
end
warning(warningState);
fprintf(1,'Outlines compared: %d\n',Ncompared);
assert(Ncompared > 400);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Wrong inputs are errors
figNum = 20003;
titleString = sprintf('TEST case: Wrong inputs are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

square = [0 0; 2 0; 2 2; 0 2; 0 0];
movingCorners = fcn_VSkel_movingCornersFromLoops(square);
badCalls = {@() fcn_VSkel_movingCornersAtCut(square, 0.5), 'VSkel:badInput'; ...
    @() fcn_VSkel_movingCornersAtCut(movingCorners, [0.1; 0.2]), 'VSkel:badInput'; ...
    @() fcn_VSkel_movingCornersAtCut(movingCorners, nan), 'VSkel:badInput'; ...
    @() fcn_VSkel_movingCornersAtCut(movingCorners, -0.1), 'VSkel:movingCorners:negativeCut'; ...
    @() fcn_VSkel_movingCornersAtCut(movingCorners, -0.1, FigNum=-1), 'VSkel:movingCorners:negativeCut'};
for ith_call = 1:size(badCalls,1)
    errorFound = '';
    try
        badCalls{ith_call,1}();
    catch errorInfo
        errorFound = errorInfo.identifier;
    end
    assert(strcmp(errorFound,badCalls{ith_call,2}), 'call %d gave "%s"', ith_call, errorFound);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A list whose corners do not pair up is an error
figNum = 20004;
titleString = sprintf('TEST case: A list whose corners do not pair up is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% One corner taken out: better an error than a wrong outline
movingCorners = fcn_VSkel_movingCornersFromLoops([0 0; 2 0; 2 2; 0 2; 0 0]);
for fieldName = {'Start','StartCut','EndCut','Direction','Lines','OnStraightWall'}
    movingCorners.(fieldName{1})(2,:) = [];
end
errorFound = '';
try
    fcn_VSkel_movingCornersAtCut(movingCorners, 0.5);
catch errorInfo
    errorFound = errorInfo.identifier;
end
assert(strcmp(errorFound,'VSkel:movingCorners:notPaired'));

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

movingCorners = fcn_VSkel_movingCornersFromLoops(fcn_VSkel_loadTestShape('showcase floor plan'));
assert(~isempty(fcn_VSkel_movingCornersAtCut(movingCorners, 0.2, FigNum=[])));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

movingCorners = fcn_VSkel_movingCornersFromLoops(fcn_VSkel_loadTestShape('showcase floor plan'));
assert(isequaln(fcn_VSkel_movingCornersAtCut(movingCorners, 0.2), fcn_VSkel_movingCornersAtCut(movingCorners, 0.2, FigNum=-1)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum); close(figNum);

Niterations = 100;
movingCorners = fcn_VSkel_movingCornersFromLoops(fcn_VSkel_loadTestShape('showcase floor plan'));
tic;
for ith_test = 1:Niterations
    fcn_VSkel_movingCornersAtCut(movingCorners, 0.2, FigNum=[]);
end
slow_method = toc;
tic;
for ith_test = 1:Niterations
    fcn_VSkel_movingCornersAtCut(movingCorners, 0.2, FigNum=-1);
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

% (none)

%% Fail conditions
if 1==0

    %% Fails because the list says nothing about growing
    movingCorners = fcn_VSkel_movingCornersFromLoops([0 0; 2 0; 2 2; 0 2; 0 0]);
    fcn_VSkel_movingCornersAtCut(movingCorners, -0.1);

end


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

%% fcn_INTERNAL_areaOf
function totalArea = fcn_INTERNAL_areaOf(outlinePoints)
% The area inside closed loops with a NaN row after each, holes taken off.
% Measured from the first point: far from the origin, digits would be lost
totalArea = 0;
if ~isempty(outlinePoints)
    outlinePoints = outlinePoints - outlinePoints(1,:);
    isStep = ~any(isnan([outlinePoints(1:end-1,:) outlinePoints(2:end,:)]),2);
    fromPoints = outlinePoints([isStep; false],:);
    toPoints   = outlinePoints([false; isStep],:);
    totalArea = 0.5*sum(fromPoints(:,1).*toPoints(:,2) - toPoints(:,1).*fromPoints(:,2));
end
end % Ends fcn_INTERNAL_areaOf

%% fcn_INTERNAL_farthest
function distance = fcn_INTERNAL_farthest(outlinePoints, otherPoints)
% How far a corner of a loop with area can be from the other outline
distance = 0;
if isempty(outlinePoints) || isempty(otherPoints)
    return
end
loopBreaks = [0; find(isnan(outlinePoints(:,1)))];
corners = zeros(0,2);
for ith_loop = 1:numel(loopBreaks)-1
    thisLoop = outlinePoints(loopBreaks(ith_loop)+1:loopBreaks(ith_loop+1)-1,:);
    if size(thisLoop,1)>3 % not a segment there and back
        corners = [corners; thisLoop]; %#ok<AGROW>
    end
end
nearest = inf(size(corners,1),1);
for ith_row = find(~any(isnan([otherPoints(1:end-1,:) otherPoints(2:end,:)]),2))'
    thisStep = otherPoints(ith_row+1,:) - otherPoints(ith_row,:);
    share = max(0, min(1, (corners - otherPoints(ith_row,:))*thisStep'/max(thisStep*thisStep',realmin)));
    nearest = min(nearest, vecnorm(corners - otherPoints(ith_row,:) - share.*thisStep,2,2));
end
distance = max([nearest; 0]);
end % Ends fcn_INTERNAL_farthest
