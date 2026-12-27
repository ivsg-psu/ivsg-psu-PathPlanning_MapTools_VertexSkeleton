% script_test_fcn_VSkel_shapeAtCutDirect.m
% tests fcn_VSkel_shapeAtCutDirect.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write (VertexSkeleton W055, Q197 B)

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

%% DEMO case: A warehouse with two pillars, every wall moved in by 0.4
figNum = 10001;
titleString = sprintf('DEMO case: A warehouse with two pillars, every wall moved in by 0.4');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The shape: a cell array of closed loops, the outer loop counter-clockwise
% and the holes clockwise
loops = fcn_VSkel_loadTestShape('showcase warehouse');

% How far every wall moves inward
thisCut = 0.4;

% The call, exactly as you would type it:
%   loops   - the shape (one closed loop, or a cell array of them)
%   thisCut - how far every wall moves inward (0 or more)
%   FigNum  - the figure to plot the outline in
outlinePoints = fcn_VSkel_shapeAtCutDirect(loops, thisCut, FigNum=figNum);

% For automatic testing only: check the results
% Check variable types and sizes
assert(isnumeric(outlinePoints));
assert(size(outlinePoints,2)==2);
assert(sum(isnan(outlinePoints(:,1)))==3); % the outline and two pillars

% Check variable values: every strip is less than half as wide as the
% narrowest gap, so each loop only moves. Outline: 19.2 x 9.2 less the dock
% notch, 4.8 wide and 3 deep; pillars 1.8 x 1.8 and 2.3 x 2.2
assert(abs(fcn_INTERNAL_outlineArea(outlinePoints) - (19.2*9.2 - 4.8*3 - 1.8^2 - 2.3*2.2)) < 1E-10);

% Make sure plot opened up: find this case's figure by its number (never
% gcf: in hidden runs MATLAB can make an earlier figure current)
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(figHandle));
assert(~isempty(findobj(figHandle,'Type','axes')));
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

%% TEST case: A square at cuts 0 and 0.5, worked by hand
figNum = 20001;
titleString = sprintf('TEST case: A square at cuts 0 and 0.5, worked by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% One loop, given as a matrix. At cut 0 it is the square itself; at 0.5 every
% wall has moved in by 0.5
square = [0 0; 2 0; 2 2; 0 2; 0 0];
for thisCut = [0 0.5]
    outlinePoints = fcn_VSkel_shapeAtCutDirect(square, thisCut);
    low = thisCut; high = 2-thisCut;
    expectedCorners = [low low; high low; high high; low high];
    assert(isequal(size(outlinePoints), [6 2]));
    assert(all(isnan(outlinePoints(6,:))));
    assert(isequal(outlinePoints(1,:), outlinePoints(5,:)));
    assert(max(abs(sortrows(round(outlinePoints(1:4,:),9)) - sortrows(expectedCorners)),[],'all') < 1E-8);
    assert(abs(fcn_INTERNAL_outlineArea(outlinePoints) - (2-2*thisCut)^2) < 1E-12); % plus: counter-clockwise
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A ring, before and after its hole reaches the walls
figNum = 20002;
titleString = sprintf('TEST case: A ring, before and after its hole reaches the walls');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The 10 x 5 rectangle with a 2 x 3 hole, 1 from the bottom and top walls
loops = fcn_VSkel_loadTestShape('ring');

% At 0.25: 9.5 x 4.5 with a hole 2.5 x 3.5
outlinePoints = fcn_VSkel_shapeAtCutDirect(loops, 0.25);
assert(sum(isnan(outlinePoints(:,1)))==2);
assert(abs(fcn_INTERNAL_outlineArea(outlinePoints) - (9.5*4.5 - 2.5*3.5)) < 1E-10);

% At 1: two rooms, left and right of the hole, each 2 x 3
outlinePoints = fcn_VSkel_shapeAtCutDirect(loops, 1);
assert(sum(isnan(outlinePoints(:,1)))==2);
assert(abs(fcn_INTERNAL_outlineArea(outlinePoints) - 2*(2*3)) < 1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Nothing left past the last cut, and nothing in a line or a point
figNum = 20003;
titleString = sprintf('TEST case: Nothing left past the last cut, and nothing in a line or a point');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

assert(isequal(size(fcn_VSkel_shapeAtCutDirect([0 0; 2 0; 2 2; 0 2; 0 0], 1)), [0 2]));
assert(isequal(size(fcn_VSkel_shapeAtCutDirect([0 0; 2 0; 2 2; 0 2; 0 0], 10)), [0 2]));
assert(isequal(size(fcn_VSkel_shapeAtCutDirect(fcn_VSkel_loadTestShape('single line'), 0.1)), [0 2]));
assert(isequal(size(fcn_VSkel_shapeAtCutDirect(fcn_VSkel_loadTestShape('single point'), 0.1)), [0 2]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A negative cut and a 3D loop are errors
figNum = 20004;
titleString = sprintf('TEST case: A negative cut and a 3D loop are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

square = [0 0; 2 0; 2 2; 0 2; 0 0];
for figNumOption = {[], -1}
    assert(strcmp(fcn_INTERNAL_errorOf(@() fcn_VSkel_shapeAtCutDirect(square, -0.1, FigNum=figNumOption{1})), 'VSkel:shapeAtCutNegative'));
end
assert(strcmp(fcn_INTERNAL_errorOf(@() fcn_VSkel_shapeAtCutDirect([square zeros(5,1)], 0.1)), 'VSkel:badInput'));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The same shape as the skeleton gives, for every test shape
figNum = 20005;
titleString = sprintf('TEST case: The same shape as the skeleton gives, for every test shape');
fprintf(1,'Figure %.0f: %s (about 10 s)\n',figNum, titleString);
figure(figNum); close(figNum);

% Two separate methods: this function never finds the skeleton. Every named
% shape, and the random kinds with three seeds each, at four cuts
shapeNames = fcn_VSkel_loadTestShape('list');
warningState = warning('off','all'); % some shapes are cleaned up, with a warning
Ncompared = 0;
Nevents = 0;
for ith_shape = 1:numel(shapeNames)
    if any(strcmp(shapeNames{ith_shape}, {'single point','single line'}))
        continue
    end
    if startsWith(shapeNames{ith_shape},'random')
        seeds = 1:3;
    else
        seeds = 1;
    end
    for seed = seeds
        loops = fcn_VSkel_loadTestShape(shapeNames{ith_shape}, Seed=seed);
        [cut_distance, vertexSkeleton, flatCut] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
        storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
        % The cuts of the events themselves too, where parts vanish, touch or
        % come apart: the same area. (An early draft, which used polyshape,
        % lost the hole of 'hole with a sharp corner' where it touches the
        % wall, and only there)
        allPoints = vertcat(loops{:});
        shapeSize = max(max(allPoints,[],1) - min(allPoints,[],1));
        for thisCut = cut_distance(cut_distance>0 & cut_distance<=flatCut)'
            direct = fcn_VSkel_shapeAtCutDirect(loops, thisCut, FigNum=-1);
            areaDifference = fcn_INTERNAL_outlineArea(direct) - fcn_INTERNAL_outlineArea(fcn_VSkel_shapeAtCut(storedSkeleton, thisCut, FigNum=-1));
            assert(abs(areaDifference) < 1E-10*shapeSize^2, '%s, seed %d, event at cut %g: the areas differ by %g', shapeNames{ith_shape}, seed, thisCut, areaDifference);
            Nevents = Nevents + 1;
        end
        for thisCut = [0.1 0.35 0.6 0.85]*flatCut
            fromSkeleton = fcn_VSkel_shapeAtCut(storedSkeleton, thisCut, FigNum=-1);
            direct = fcn_VSkel_shapeAtCutDirect(loops, thisCut, FigNum=-1);
            fcn_INTERNAL_assertSameShape(direct, fromSkeleton, loops, sprintf('%s, seed %d, cut %g', shapeNames{ith_shape}, seed, thisCut));
            Ncompared = Ncompared + 1;
        end
    end
end
warning(warningState);
fprintf(1,'Shapes at a cut compared: %d, and %d at the cut of an event\n',Ncompared,Nevents);
assert(Ncompared > 200);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Two tips that meet and leave a new inward corner
figNum = 20006;
titleString = sprintf('TEST case: Two tips that meet and leave a new inward corner');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The two tips, (5,4) and (5,6), lean to the left. They meet at one moment on
% the line y = 5, and the left part then has a new inward corner there. Without a
% new path from that place, the function's strips would leave a gap. Also
% turned by 20 degrees, so the moments are equal only to rounding
leaningTips = [0 0; 5.8 0; 5 4; 8.2 0; 12 0; 12 10; 8.2 10; 5 6; 5.8 10; 0 10; 0 0];
turn = [cosd(20) sind(20); -sind(20) cosd(20)];
for loopHere = {leaningTips, leaningTips*turn}
    loops = loopHere(1);
    [cut_distance, vertexSkeleton, flatCut] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
    storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
    for thisCut = [0.1 0.25 0.3 0.5 0.8]*flatCut
        fcn_INTERNAL_assertSameShape(fcn_VSkel_shapeAtCutDirect(loops, thisCut), ...
            fcn_VSkel_shapeAtCut(storedSkeleton, thisCut), loops, sprintf('leaning tips, cut %g', thisCut));
    end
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

outlinePoints = fcn_VSkel_shapeAtCutDirect([0 0; 2 0; 2 2; 0 2; 0 0], 0.5, FigNum=[]);
assert(abs(fcn_INTERNAL_outlineArea(outlinePoints) - 1) < 1E-12);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Fast mode gives the same result as normal mode
loops = fcn_VSkel_loadTestShape('showcase floor plan');
assert(isequaln(fcn_VSkel_shapeAtCutDirect(loops, 0.4, FigNum=[]), fcn_VSkel_shapeAtCutDirect(loops, 0.4, FigNum=-1)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 20;
loops = fcn_VSkel_loadTestShape('showcase floor plan');

tic;
for ith_test = 1:Niterations
    outlinePoints = fcn_VSkel_shapeAtCutDirect(loops, 0.4, FigNum=[]);
end
slow_method = toc;

tic;
for ith_test = 1:Niterations
    outlinePoints = fcn_VSkel_shapeAtCutDirect(loops, 0.4, FigNum=-1);
end
fast_method = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% Plot results as bar chart
figHandle = figure(373737);
clf(figHandle);
axesHandle = axes(figHandle);
barLabels = {'Normal mode','Fast mode (FigNum=-1)'};
X = categorical(barLabels);
X = reordercats(X,barLabels); % Forces bars to appear in this exact order, not alphabetized
Y = [slow_method fast_method]*1000/Niterations;
bar(axesHandle,X,Y)
ylabel(axesHandle,'Execution time (Milliseconds)')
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

    %% Fails because the cut is negative (growing outward is fcn_VSkel_openSpaceSkeleton's job)
    fcn_VSkel_shapeAtCutDirect([0 0; 2 0; 2 2; 0 2; 0 0], -1);

    %% Fails because the cut is not one number
    fcn_VSkel_shapeAtCutDirect([0 0; 2 0; 2 2; 0 2; 0 0], [0.1 0.2]);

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

%% fcn_INTERNAL_assertSameShape
function fcn_INTERNAL_assertSameShape(direct, fromSkeleton, loops, label)
% The two outlines enclose the same area in the same place, and have the
% same corners. Lines without area, and points in the middle of a straight
% wall, are only in the skeleton's outline, so they are left out first
allPoints = vertcat(loops{:});
shapeSize = max(max(allPoints,[],1) - min(allPoints,[],1));
[directLoops, skeletonLoops] = deal(fcn_INTERNAL_splitLoops(direct, shapeSize), fcn_INTERNAL_splitLoops(fromSkeleton, shapeSize));
assert(numel(directLoops)==numel(skeletonLoops), '%s: %d loops, the skeleton gives %d', label, numel(directLoops), numel(skeletonLoops));
assert(abs(fcn_INTERNAL_outlineArea(direct) - fcn_INTERNAL_outlineArea(fromSkeleton)) < 1E-10*shapeSize^2, '%s: the areas differ', label);
cornersDirect   = vertcat(zeros(0,2), directLoops{:});
cornersSkeleton = vertcat(zeros(0,2), skeletonLoops{:});
for pair = {cornersDirect, cornersSkeleton; cornersSkeleton, cornersDirect}'
    for ith_corner = 1:size(pair{1},1)
        assert(min(vecnorm(pair{2} - pair{1}(ith_corner,:),2,2)) < 1E-7*shapeSize, '%s: a corner is missing or moved', label);
    end
end
end % Ends fcn_INTERNAL_assertSameShape

%% fcn_INTERNAL_splitLoops
function loopCorners = fcn_INTERNAL_splitLoops(outlinePoints, shapeSize)
% The corners of each loop that has area, without repeated points and
% points on a straight wall
loopCorners = {};
loopBreaks = [0; find(isnan(outlinePoints(:,1)))];
for ith_loop = 1:numel(loopBreaks)-1
    thisLoop = outlinePoints(loopBreaks(ith_loop)+1:loopBreaks(ith_loop+1)-1, :);
    if abs(fcn_INTERNAL_signedArea(thisLoop)) < 1E-11*shapeSize^2
        continue
    end
    corners = thisLoop(1:end-1,:);
    corners = corners(vecnorm(corners - corners([end 1:end-1],:),2,2) > 1E-9*shapeSize,:);
    stepIn  = corners - corners([end 1:end-1],:);   stepIn  = stepIn./vecnorm(stepIn,2,2);
    stepOut = corners([2:end 1],:) - corners;       stepOut = stepOut./vecnorm(stepOut,2,2);
    isCorner = abs(stepIn(:,1).*stepOut(:,2) - stepIn(:,2).*stepOut(:,1)) > 1E-6;
    loopCorners{end+1} = corners(isCorner,:); %#ok<AGROW>
end
end % Ends fcn_INTERNAL_splitLoops

%% fcn_INTERNAL_outlineArea
function totalArea = fcn_INTERNAL_outlineArea(outlinePoints)
% The area inside the loops of an outline (NaN rows between loops): the
% signed areas of all its loops added up (outer loops counter-clockwise
% count plus, holes clockwise count minus)
totalArea = 0;
loopBreaks = [0; find(isnan(outlinePoints(:,1)))];
for ith_loop = 1:numel(loopBreaks)-1
    totalArea = totalArea + fcn_INTERNAL_signedArea(outlinePoints(loopBreaks(ith_loop)+1:loopBreaks(ith_loop+1)-1, :));
end
end % Ends fcn_INTERNAL_outlineArea

%% fcn_INTERNAL_signedArea
function loopArea = fcn_INTERNAL_signedArea(thisLoop)
% A closed loop's area (shoelace formula, measured from its first point):
% plus when counter-clockwise, minus when clockwise
thisLoop = thisLoop - thisLoop(1,:);
loopArea = 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
end % Ends fcn_INTERNAL_signedArea

%% fcn_INTERNAL_errorOf
function identifier = fcn_INTERNAL_errorOf(functionToCall)
% The identifier of the error a call stops with ('' if it does not stop)
identifier = '';
try
    functionToCall();
catch errorInfo
    identifier = errorInfo.identifier;
end
end % Ends fcn_INTERNAL_errorOf
