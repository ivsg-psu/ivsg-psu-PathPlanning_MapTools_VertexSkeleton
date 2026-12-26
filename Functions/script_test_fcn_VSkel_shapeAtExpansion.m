% script_test_fcn_VSkel_shapeAtExpansion.m
% tests fcn_VSkel_shapeAtExpansion.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write, card #1 (fields of shapes) plan step 4, W035; pruning by
%   % depth (D067, D068)

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: A drawn tree grown back to full size from a skeleton pruned by 2 levels
figNum = 10001;
titleString = sprintf('DEMO case: A drawn tree grown back to full size from a skeleton pruned by 2 levels');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A test shape, its vertex skeleton, and the skeleton stored for fast reading
loops = fcn_VSkel_loadTestShape('drawn tree');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=-1);

% Grow it from its seed by its final cut: back to the size of the original
thisExpansion = cut_distance(end);

% The call, exactly as you would type it:
%   storedSkeleton - the stored skeleton, from fcn_VSkel_storeSkeleton
%   thisExpansion  - how far to grow the shape from its seed
%   PruneDepths    - how many depths of the skeleton to prune first
%   FigNum         - the figure to plot the outline in
[outlinePoints, thisCut, flagStopped] = fcn_VSkel_shapeAtExpansion(storedSkeleton, thisExpansion, PruneDepths=2, FigNum=figNum);

% For automatic testing only: check the results
% Check variable types and sizes
assert(isnumeric(outlinePoints) && size(outlinePoints,2)==2);
assert(isscalar(thisCut) && islogical(flagStopped));

% Make sure plot opened up: find this case's figure by its number (never
% gcf: in hidden runs MATLAB can make an earlier figure current)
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

%% TEST case: Nothing pruned: inside, the same as fcn_VSkel_shapeAtCut
figNum = 20001;
titleString = sprintf('TEST case: Nothing pruned: inside, the same as fcn_VSkel_shapeAtCut');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

loops = fcn_VSkel_loadTestShape('showcase floor plan');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
finalCut = cut_distance(end);
for thisExpansion = [0.1 0.4 0.7 1]*finalCut
    [outlinePoints, thisCut] = fcn_VSkel_shapeAtExpansion(storedSkeleton, thisExpansion);
    assert(abs(thisCut - (finalCut - thisExpansion)) < 1E-12);
    assert(isequaln(outlinePoints, fcn_VSkel_shapeAtCut(storedSkeleton, finalCut - thisExpansion)));
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Nothing pruned: outside, the same as a one-member field
figNum = 20002;
titleString = sprintf('TEST case: Nothing pruned: outside, the same as a one-member field');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Grown past the original (e above the final cut) by less than 0.5, where
% the notch closes: the same corners (listed from another start)
notchShape = [0 0; 5 0; 5 3; 3 3; 3 1; 2 1; 2 3; 0 3; 0 0];
field = fcn_VSkel_fieldBuild({notchShape}, FigNum=-1);
for thisExpansion = field.FinalCut + [0.2 0.45]
    [outlinePoints, thisCut, flagStopped] = fcn_VSkel_shapeAtExpansion(field.Stored, thisExpansion);
    [fieldOutlines, fieldCuts] = fcn_VSkel_fieldAtValue(field, thisExpansion, Alignment='expansion');
    theseCorners = sortrows(round(outlinePoints(1:8,:), 9));
    fieldCorners = sortrows(round(fieldOutlines{1}(1:8,:), 9));
    assert(max(abs(theseCorners - fieldCorners), [], 'all') < 1E-8);
    assert(abs(thisCut - fieldCuts) < 1E-12 && ~flagStopped);
end
% Past it, this function stops, at the library's first outward cut; the
% field goes on (Q189 A)
warningState = warning('off','VSkel:shapeAtExpansion:pastFirstOutwardEvent');
[~, thisCut, flagStopped] = fcn_VSkel_shapeAtExpansion(field.Stored, field.FinalCut + 0.8);
warning(warningState);
assert(flagStopped && abs(thisCut - (-0.5)) < 1E-12);
assert(abs(fcn_VSkel_polytopeFirstOutwardCut(field.Skeleton, FigNum=-1) - (-0.5)) < 1E-12);
[~, fieldCuts] = fcn_VSkel_fieldAtValue(field, field.FinalCut + 0.8, Alignment='expansion');
assert(abs(fieldCuts - (-0.8)) < 1E-12);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Pruned by 1 level: a square with one corner cut grows back to the full square
figNum = 20003;
titleString = sprintf('TEST case: Pruned by 1 level: a square with one corner cut grows back to the full square');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The 10 x 10 square with its corner cut by a short wall from (10,8.5) to
% (8,10): that wall is gone at cut 3 (the end of depth 1). Pruned by 1
% level, the skeleton starts there with 4 walls, so grown back to full
% size (e = 5, cut 0) it is the whole 10 x 10 square: area 100, where the
% original has 100 - 1.5 = 98.5. Worked by hand.
loops = fcn_VSkel_loadTestShape('square, one corner cut');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
assert(max(abs(cut_distance - [0; 3; 5])) < 1E-10);
[outlinePruned, thisCut, flagStopped] = fcn_VSkel_shapeAtExpansion(storedSkeleton, 5, PruneDepths=1);
assert(abs(thisCut) < 1E-12 && ~flagStopped);
assert(abs(fcn_INTERNAL_outlineArea(outlinePruned) - 100) < 1E-9);
assert(sum(~isnan(outlinePruned(:,1))) == 5);   % 4 corners, the first repeated
outlineFull = fcn_VSkel_shapeAtExpansion(storedSkeleton, 5);
assert(abs(fcn_INTERNAL_outlineArea(outlineFull) - 98.5) < 1E-9);
% Inside depth 2 (e up to 2, cut 3 or more) the pruned and full shapes agree
for thisExpansion = [0.5 1 2]
    assert(isequaln(fcn_VSkel_shapeAtExpansion(storedSkeleton, thisExpansion, PruneDepths=1), ...
        fcn_VSkel_shapeAtExpansion(storedSkeleton, thisExpansion)));
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Gone past the final cut; too many levels is an error
figNum = 20004;
titleString = sprintf('TEST case: Gone past the final cut; too many levels is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

loops = fcn_VSkel_loadTestShape('square, one corner cut');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
for thisExpansion = [0 -1]
    outlinePoints = fcn_VSkel_shapeAtExpansion(storedSkeleton, thisExpansion);
    assert(isempty(outlinePoints) && size(outlinePoints,2)==2);
end
% Two stretches have area, so at most 1 level can be pruned, in normal
% and in fast mode
for figNumOption = {[], -1}
    flagErrored = false;
    try
        fcn_VSkel_shapeAtExpansion(storedSkeleton, 1, PruneDepths=2, FigNum=figNumOption{1});
    catch errorInfo
        flagErrored = true;
        assert(strcmp(errorInfo.identifier, 'VSkel:shapeAtExpansionTooManyLevels'));
    end
    assert(flagErrored);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Pruned shapes on the drawn shapes: exact inside, never crossing
figNum = 20005;
titleString = sprintf('TEST case: Pruned shapes on the drawn shapes: exact inside, never crossing');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% For each level, inside depth N+1 the pruned shape is the full shape, and
% grown to full size no loop of its outline crosses itself (separate
% pieces may overlap: their union is the shape)
warningState = warning('off','VSkel:shapeAtExpansion:pastFirstOutwardEvent');
for shapeName = {'drawn horse','drawn tree','drawn dog'}
    loops = fcn_VSkel_loadTestShape(shapeName{1});
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
    storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
    finalCut = cut_distance(end);
    for pruneDepths = 1:min(3, numel(cut_distance)-2)
        insideExpansion = 0.5*(finalCut - cut_distance(pruneDepths+1));
        assert(isequaln(fcn_VSkel_shapeAtExpansion(storedSkeleton, insideExpansion, PruneDepths=pruneDepths), ...
            fcn_VSkel_shapeAtExpansion(storedSkeleton, insideExpansion)));
        outlinePruned = fcn_VSkel_shapeAtExpansion(storedSkeleton, finalCut, PruneDepths=pruneDepths);
        assert(~fcn_INTERNAL_crossesItself(outlinePruned), '%s pruned by %d crosses itself', shapeName{1}, pruneDepths);
    end
end
warning(warningState);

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

[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton({[0 0; 2 0; 2 2; 0 2; 0 0]}, FigNum=-1);
storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
outlinePoints = fcn_VSkel_shapeAtExpansion(storedSkeleton, 0.5, FigNum=[]);
assert(abs(fcn_INTERNAL_outlineArea(outlinePoints) - 1) < 1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Fast mode gives the same result as normal mode
loops = fcn_VSkel_loadTestShape('drawn horse');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
outlineNormal = fcn_VSkel_shapeAtExpansion(storedSkeleton, 0.6*cut_distance(end), PruneDepths=1, FigNum=[]);
outlineFast = fcn_VSkel_shapeAtExpansion(storedSkeleton, 0.6*cut_distance(end), PruneDepths=1, FigNum=-1);
assert(isequaln(outlineNormal, outlineFast));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 200;
loops = fcn_VSkel_loadTestShape('drawn horse');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=-1);

tic;
for ith_test = 1:Niterations
    outlinePoints = fcn_VSkel_shapeAtExpansion(storedSkeleton, 0.6*cut_distance(end), PruneDepths=1, FigNum=[]);
end
slow_method = toc;

tic;
for ith_test = 1:Niterations
    outlinePoints = fcn_VSkel_shapeAtExpansion(storedSkeleton, 0.6*cut_distance(end), PruneDepths=1, FigNum=-1);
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
Y = [slow_method fast_method]*1000/Niterations;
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

%% BUG case 90001: two legs of the pruned horse grew into each other (B036)
figNum = 90001;
titleString = sprintf('BUG case: two legs of the pruned horse grew into each other (B036)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Found 2026-12-17: pruned by 2 or 3 depths and grown back to full size,
% the drawn horse's outline crossed itself (legs meeting at cut -0.051 and
% -0.061) before the wall-length rule stopped it (-0.064). The stop now
% also looks for a corner reaching a wall of its own loop: it stops
% before -0.051 and -0.061, and the outline does not cross itself.
loops = fcn_VSkel_loadTestShape('drawn horse');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
warningState = warning('off','VSkel:shapeAtExpansion:pastFirstOutwardEvent');
crossingCuts = [-0.051 -0.061];   % measured by claudeRun_crossProbeB036.m, steps of about 0.0026
for pruneDepths = 2:3
    [outlinePruned, thisCut, flagStopped] = fcn_VSkel_shapeAtExpansion(storedSkeleton, 2*cut_distance(end), PruneDepths=pruneDepths);
    assert(flagStopped);
    assert(thisCut > crossingCuts(pruneDepths-1) - 0.003);
    assert(~fcn_INTERNAL_crossesItself(outlinePruned));
end
warning(warningState);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Fail conditions
if 1==0

    %% Fails because PruneDepths is not a whole number
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton({[0 0; 2 0; 2 2; 0 2; 0 0]}, FigNum=-1);
    storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
    fcn_VSkel_shapeAtExpansion(storedSkeleton, 0.5, PruneDepths=1.5);

    %% Fails because the expansion is not one number
    fcn_VSkel_shapeAtExpansion(storedSkeleton, [0.1 0.2]);

    %% Fails because the stored skeleton is missing a field
    fcn_VSkel_shapeAtExpansion(struct('Cuts', 0), 0.1);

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

%% fcn_INTERNAL_outlineArea
function totalArea = fcn_INTERNAL_outlineArea(outlinePoints)
% The area inside the loops of an outline (NaN rows between loops): the
% signed areas of all its loops added up; 0 for points and segments
totalArea = 0;
loopBreaks = [0; find(isnan(outlinePoints(:,1))); size(outlinePoints,1)+1];
for ith_loop = 1:numel(loopBreaks)-1
    thisLoop = outlinePoints(loopBreaks(ith_loop)+1:loopBreaks(ith_loop+1)-1, :);
    if size(thisLoop,1) >= 4
        totalArea = totalArea + 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
    end
end
end % Ends fcn_INTERNAL_outlineArea

%% fcn_INTERNAL_crossesItself
function flagCrosses = fcn_INTERNAL_crossesItself(outlinePoints)
% True when two walls of one loop of the outline that are not neighbours
% cross (each strictly between its ends). Walls of separate loops (pieces)
% may cross: pieces of a pruned shape overlap, and their union is the shape.
walls = zeros(0,4);
loopBreaks = [0; find(isnan(outlinePoints(:,1))); size(outlinePoints,1)+1];
wallLoop = zeros(0,1);
for ith_loop = 1:numel(loopBreaks)-1
    thisLoop = outlinePoints(loopBreaks(ith_loop)+1:loopBreaks(ith_loop+1)-1, :);
    walls = [walls; thisLoop(1:end-1,:) thisLoop(2:end,:)]; %#ok<AGROW>
    wallLoop = [wallLoop; ith_loop*ones(size(thisLoop,1)-1,1)]; %#ok<AGROW>
end
flagCrosses = false;
Nwalls = size(walls,1);
for ith_wall = 1:Nwalls-1
    for jth_wall = ith_wall+1:Nwalls
        if wallLoop(ith_wall)~=wallLoop(jth_wall)
            continue
        end
        loopWalls = find(wallLoop==wallLoop(ith_wall));
        if jth_wall==ith_wall+1 || (ith_wall==loopWalls(1) && jth_wall==loopWalls(end))
            continue
        end
        p = walls(ith_wall,1:2); r = walls(ith_wall,3:4) - p;
        q = walls(jth_wall,1:2); s = walls(jth_wall,3:4) - q;
        denominator = r(1)*s(2) - r(2)*s(1);
        if abs(denominator) < 1E-14
            continue
        end
        t = ((q(1)-p(1))*s(2) - (q(2)-p(2))*s(1))/denominator;
        u = ((q(1)-p(1))*r(2) - (q(2)-p(2))*r(1))/denominator;
        if t > 1E-9 && t < 1-1E-9 && u > 1E-9 && u < 1-1E-9
            flagCrosses = true;
            return
        end
    end
end
end % Ends fcn_INTERNAL_crossesItself
