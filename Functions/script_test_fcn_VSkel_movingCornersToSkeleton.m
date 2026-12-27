% script_test_fcn_VSkel_movingCornersToSkeleton.m
% tests fcn_VSkel_movingCornersToSkeleton.m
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

%% DEMO case: The skeleton of a map, for the library's other functions
figNum = 10001;
titleString = sprintf('DEMO case: The skeleton of a map, for the library''s other functions');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The map, and its list of moving corners
loops = fcn_VSkel_loadTestShape('rooms and hallways', Seed=1, NumRooms=6);
movingCorners = fcn_VSkel_movingCornersFromLoops(loops);

% The call, exactly as you would type it:
%   movingCorners - what fcn_VSkel_movingCornersFromLoops gave
%   FigNum        - the figure to plot the skeleton in
[cut_distance, vertexSkeleton] = fcn_VSkel_movingCornersToSkeleton(movingCorners, FigNum=figNum);

% Any function that takes a skeleton now takes this one, for example
storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton);

% For automatic testing only: check the results
assert(cut_distance(1)==0 && issorted(cut_distance) && numel(vertexSkeleton)==numel(cut_distance));
assert(numel(storedSkeleton.Cuts)==numel(cut_distance));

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

% The square: four corners, then the point in the middle, at a cut of 1
[cut_distance, vertexSkeleton, flatCut] = fcn_VSkel_movingCornersToSkeleton(fcn_VSkel_movingCornersFromLoops([0 0; 2 0; 2 2; 0 2; 0 0]));
assert(max(abs(cut_distance - [0; 1])) < 1E-9 && abs(flatCut - 1) < 1E-9);
assert(size(vertexSkeleton(1).polytope.Vertices,1)==4 && abs(vertexSkeleton(1).polytope.min_cut - 1) < 1E-9);
assert(max(abs(vertexSkeleton(2).polytope.Vertices - [1 1])) < 1E-9 && isequal(size(vertexSkeleton(2).polytope.Faces),[0 2]));

% The rectangle: flat at 1, gone at 2
[cut_distance, vertexSkeleton, flatCut] = fcn_VSkel_movingCornersToSkeleton(fcn_VSkel_movingCornersFromLoops([0 0; 4 0; 4 2; 0 2; 0 0]));
assert(max(abs(cut_distance - [0; 1; 2])) < 1E-9 && abs(flatCut - 1) < 1E-9);
assert(isequal(vertexSkeleton(2).polytope.Faces,[1 2; 2 1]));
assert(max(abs(sortrows(vertexSkeleton(2).polytope.Vertices) - [1 1; 3 1]),[],'all') < 1E-9);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The library's skeleton, for every test shape and random ones
figNum = 20002;
titleString = sprintf('TEST case: The library''s skeleton, for every test shape and random ones');
fprintf(1,'Figure %.0f: %s (about 15 s)\n',figNum, titleString);
figure(figNum); close(figNum);

% Two separate methods. Compared: the cuts of all events, the length of the
% network of paths, the area just before and just after every event, and
% every corner halfway between events
shapeNames = fcn_VSkel_loadTestShape('list');
warningState = warning('off','all'); % some shapes are cleaned up, with a warning
Ncompared = 0;
for ith_shape = 1:numel(shapeNames)
    if any(strcmp(shapeNames{ith_shape}, {'single point','single line'}))
        continue
    end
    seeds = 1;
    if startsWith(shapeNames{ith_shape},'random') || startsWith(shapeNames{ith_shape},'rooms')
        seeds = 1:8;
    end
    for seed = seeds
        loops = fcn_VSkel_loadTestShape(shapeNames{ith_shape}, Seed=seed);
        [libraryCuts, librarySkeleton, libraryFlatCut] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
        movingCorners = fcn_VSkel_movingCornersFromLoops(loops, FigNum=-1);
        [cut_distance, vertexSkeleton, flatCut] = fcn_VSkel_movingCornersToSkeleton(movingCorners, FigNum=-1);
        [largest, flagSameCount] = fcn_INTERNAL_compare(libraryCuts, librarySkeleton, cut_distance, vertexSkeleton, movingCorners.Size);
        assert(largest < 1E-7 && flagSameCount, '%s, seed %d: the skeletons differ by %g of the size (same number of corners: %d)', ...
            shapeNames{ith_shape}, seed, largest, flagSameCount);
        assert(numel(cut_distance)==numel(libraryCuts) && max(abs(cut_distance(:) - libraryCuts(:))) < 1E-7*movingCorners.Size, ...
            '%s, seed %d: the events differ (%d and %d of them)', shapeNames{ith_shape}, seed, numel(cut_distance), numel(libraryCuts));
        lengthLibrary = fcn_INTERNAL_networkLength(libraryCuts, librarySkeleton);
        lengthHere = fcn_INTERNAL_networkLength(cut_distance, vertexSkeleton);
        assert(abs(lengthHere - lengthLibrary) < 1E-6*lengthLibrary, '%s, seed %d: paths of %g and %g', shapeNames{ith_shape}, seed, lengthHere, lengthLibrary);
        assert(abs(flatCut - libraryFlatCut) < 1E-7*movingCorners.Size, '%s, seed %d: flat at %g, not %g', shapeNames{ith_shape}, seed, flatCut, libraryFlatCut);
        Ncompared = Ncompared + 1;
    end
end
warning(warningState);
fprintf(1,'Skeletons compared: %d\n',Ncompared);
assert(Ncompared > 100);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The library's other functions give the same with either skeleton
figNum = 20003;
titleString = sprintf('TEST case: The library''s other functions give the same with either skeleton');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

loops = fcn_VSkel_loadTestShape('rooms and hallways', Seed=2, NumRooms=8);
[libraryCuts, librarySkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops);
[cut_distance, vertexSkeleton, flatCut] = fcn_VSkel_movingCornersToSkeleton(fcn_VSkel_movingCornersFromLoops(loops));

% Stored, and read at some cuts
storedLibrary = fcn_VSkel_storeSkeleton(libraryCuts, librarySkeleton);
storedHere = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton);
for thisCut = flatCut*[0 0.13 0.4 0.8]
    areaLibrary = area(fcn_INTERNAL_polyshape(fcn_VSkel_shapeAtCut(storedLibrary, thisCut)));
    areaHere = area(fcn_INTERNAL_polyshape(fcn_VSkel_shapeAtCut(storedHere, thisCut)));
    assert(abs(areaLibrary - areaHere) < 1E-8*areaLibrary);
end

% The network of paths, and a route between two places on it. (The route needs
% the paths that join each hallway to the middle of its room; without them a
% first draft found no route between rooms)
[nodes, edges, ~, clearances] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton);
assert(~isempty(edges) && all(clearances(:) > -1E-9));
endRows = [edges(1,2) edges(end,2)];
startPoint = nodes(endRows(1),1:2);
goalPoint  = nodes(endRows(2),1:2);
routeLibrary = fcn_VSkel_findHallwayRoute(libraryCuts, librarySkeleton, startPoint, goalPoint, LeaveWhenGoalSeen=false);
routeHere    = fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, startPoint, goalPoint, LeaveWhenGoalSeen=false);
lengthLibrary = sum(vecnorm(diff(routeLibrary(:,1:2)),2,2));
lengthHere    = sum(vecnorm(diff(routeHere(:,1:2)),2,2));
assert(lengthLibrary > 0 && abs(lengthLibrary - lengthHere) < 1E-6*lengthLibrary, 'routes of %g and %g', lengthLibrary, lengthHere);

% The pruned shape, the frames of an animation, and the labels: they run
prunedLoops = fcn_VSkel_shapeFromPrunedSkeleton(cut_distance, vertexSkeleton);
assert(~isempty(prunedLoops));
frameCuts = fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, FrameCuts=[0 0.2 0.5]);
assert(numel(frameCuts)==3);
textHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0, VertexLabels=true, FigNum=figNum);
assert(~isempty(textHandles));
close(figNum);

%% TEST case: Too large for memory, and wrong inputs, are errors
figNum = 20004;
titleString = sprintf('TEST case: Too large for memory, and wrong inputs, are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The limit works, and in fast mode too: it protects the computer
movingCorners = fcn_VSkel_movingCornersFromLoops(fcn_VSkel_loadTestShape('rooms and hallways', Seed=1, NumRooms=6));
badList = movingCorners;
badList.EndCut(1) = 0.5*badList.EndCut(1); % a corner gone too early
badCalls = {@() fcn_VSkel_movingCornersToSkeleton(movingCorners, MaxGigabytes=1E-6), 'VSkel:movingCorners:tooLarge'; ...
    @() fcn_VSkel_movingCornersToSkeleton(movingCorners, MaxGigabytes=1E-6, FigNum=-1), 'VSkel:movingCorners:tooLarge'; ...
    @() fcn_VSkel_movingCornersToSkeleton(movingCorners, MaxGigabytes=0), 'VSkel:badInput'; ...
    @() fcn_VSkel_movingCornersToSkeleton([0 0; 2 0; 2 2; 0 0]), 'VSkel:badInput'; ...
    @() fcn_VSkel_movingCornersToSkeleton(badList), 'VSkel:movingCorners:notPaired'};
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
cut_distance = fcn_VSkel_movingCornersToSkeleton(movingCorners, FigNum=[]);
assert(numel(cut_distance)>1);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

movingCorners = fcn_VSkel_movingCornersFromLoops(fcn_VSkel_loadTestShape('showcase floor plan'));
[cutsNormal, skeletonNormal] = fcn_VSkel_movingCornersToSkeleton(movingCorners);
[cutsFast, skeletonFast] = fcn_VSkel_movingCornersToSkeleton(movingCorners, FigNum=-1);
assert(isequal(cutsNormal, cutsFast) && isequal(skeletonNormal, skeletonFast));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum); close(figNum);

Niterations = 20;
movingCorners = fcn_VSkel_movingCornersFromLoops(fcn_VSkel_loadTestShape('showcase floor plan'));
tic;
for ith_test = 1:Niterations
    fcn_VSkel_movingCornersToSkeleton(movingCorners, FigNum=[]);
end
slow_method = toc;
tic;
for ith_test = 1:Niterations
    fcn_VSkel_movingCornersToSkeleton(movingCorners, FigNum=-1);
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

    %% Fails because the skeleton would need too much memory
    movingCorners = fcn_VSkel_movingCornersFromLoops(fcn_VSkel_loadTestShape('showcase floor plan'));
    fcn_VSkel_movingCornersToSkeleton(movingCorners, MaxGigabytes=1E-6);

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

%% fcn_INTERNAL_polyshape
function shape = fcn_INTERNAL_polyshape(outlinePoints)
% Closed loops with a NaN row after each, as a polyshape, quietly
warningState = warning('off','MATLAB:polyshape:repairedBySimplify');
warning('off','MATLAB:polyshape:boundary3Points'); % segments have no area
shape = polyshape(outlinePoints(:,1), outlinePoints(:,2));
warning(warningState);
end % Ends fcn_INTERNAL_polyshape

%% fcn_INTERNAL_networkLength
function totalLength = fcn_INTERNAL_networkLength(cut_distance, vertexSkeleton)
% The length of all paths of a skeleton together
[nodes, edges] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
totalLength = sum(vecnorm(nodes(edges(:,1),1:2) - nodes(edges(:,2),1:2),2,2));
end % Ends fcn_INTERNAL_networkLength

%% fcn_INTERNAL_compare
function [largest, flagSameCount] = fcn_INTERNAL_compare(libraryCuts, librarySkeleton, cut_distance, vertexSkeleton, shapeSize)
% The largest difference between the two in everything that has area: lengths
% as a share of the size, areas of the size squared. flagSameCount: the same
% number of corners between all events
largest = 0;
flagSameCount = true;

% Every event of a piece with area here is an event of the library
for ith_depth = 1:numel(cut_distance)
    for thisPiece = vertexSkeleton(ith_depth).polytope
        if size(thisPiece.Faces,1)>2
            largest = max(largest, min(abs(libraryCuts - cut_distance(ith_depth) - thisPiece.min_cut))/shapeSize);
        end
    end
end

for ith_depth = 1:numel(libraryCuts)-1
    middleCut = 0.5*(libraryCuts(ith_depth) + libraryCuts(ith_depth+1));
    depthHere = find(cut_distance<=middleCut,1,'last');
    for thisCut = libraryCuts(ith_depth:ith_depth+1)'
        areaLibrary = fcn_INTERNAL_areaAt(librarySkeleton(ith_depth), thisCut - libraryCuts(ith_depth));
        areaHere = fcn_INTERNAL_areaAt(vertexSkeleton(depthHere), thisCut - cut_distance(depthHere));
        largest = max(largest, abs(areaLibrary - areaHere)/shapeSize^2);
    end
    cornersLibrary = fcn_INTERNAL_cornersAt(librarySkeleton(ith_depth), middleCut - libraryCuts(ith_depth));
    cornersHere = fcn_INTERNAL_cornersAt(vertexSkeleton(depthHere), middleCut - cut_distance(depthHere));
    flagSameCount = flagSameCount && size(cornersLibrary,1)==size(cornersHere,1);
    if ~isempty(cornersLibrary) && ~isempty(cornersHere)
        distances = hypot(cornersLibrary(:,1) - cornersHere(:,1)', cornersLibrary(:,2) - cornersHere(:,2)');
        largest = max([largest; min(distances,[],2)/shapeSize; min(distances,[],1)'/shapeSize]);
    end
end
end % Ends fcn_INTERNAL_compare

%% fcn_INTERNAL_areaAt
function totalArea = fcn_INTERNAL_areaAt(thisDepth, step)
% The area of all pieces of this depth, their corners moved on by step
totalArea = 0;
for thisPiece = thisDepth.polytope
    if size(thisPiece.Faces,1)>2
        places = thisPiece.Vertices + step*thisPiece.vector_direction_of_unit_cut;
        fromPoints = places(thisPiece.Faces(:,1),:);
        toPoints   = places(thisPiece.Faces(:,2),:);
        totalArea = totalArea + 0.5*sum(fromPoints(:,1).*toPoints(:,2) - toPoints(:,1).*fromPoints(:,2));
    end
end
end % Ends fcn_INTERNAL_areaAt

%% fcn_INTERNAL_cornersAt
function corners = fcn_INTERNAL_cornersAt(thisDepth, step)
% The corners of the pieces with area, without those on a straight wall
corners = zeros(0,2);
for thisPiece = thisDepth.polytope
    Nfaces = size(thisPiece.Faces,1);
    if Nfaces<3
        continue
    end
    places = thisPiece.Vertices + step*thisPiece.vector_direction_of_unit_cut;
    before = zeros(Nfaces,1);
    after  = zeros(Nfaces,1);
    before(thisPiece.Faces(:,2)) = thisPiece.Faces(:,1);
    after(thisPiece.Faces(:,1))  = thisPiece.Faces(:,2);
    stepIn  = places - places(before,:);
    stepOut = places(after,:) - places;
    stepIn  = stepIn./vecnorm(stepIn,2,2);
    stepOut = stepOut./vecnorm(stepOut,2,2);
    isStraight = abs(stepIn(:,1).*stepOut(:,2) - stepIn(:,2).*stepOut(:,1)) < 1E-6 & sum(stepIn.*stepOut,2)>0;
    corners = [corners; places(~isStraight,:)]; %#ok<AGROW>
end
end % Ends fcn_INTERNAL_cornersAt
