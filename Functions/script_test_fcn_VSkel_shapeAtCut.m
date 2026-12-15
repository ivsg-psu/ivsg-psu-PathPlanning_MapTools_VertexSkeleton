% script_test_fcn_VSkel_shapeAtCut.m
% tests fcn_VSkel_shapeAtCut.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write, moved out of demo 8 (script_demo_VSkel_methods), VertexSkeleton W032, Q102 A

% TO-DO:
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: The shape of a floor plan at a cut of 1
figNum = 10001;
titleString = sprintf('DEMO case: The shape of a floor plan at a cut of 1');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A test shape (a cell array of loops), its vertex skeleton, and the
% skeleton stored for fast reading
loops = fcn_VSkel_loadTestShape('showcase floor plan');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=-1);

% How far every wall moves inward
thisCut = 1;

% The call, exactly as you would type it:
%   storedSkeleton - the stored skeleton, from fcn_VSkel_storeSkeleton
%   thisCut        - how far every wall moves inward (0 or more)
%   FigNum         - the figure to plot the outline in
outlinePoints = fcn_VSkel_shapeAtCut(storedSkeleton, thisCut, FigNum=figNum);

% For automatic testing only: check the results
% Check variable types and sizes
assert(isnumeric(outlinePoints));
assert(size(outlinePoints,2)==2);

% Check variable values: the shape at a cut has less area than at the start
assert(fcn_INTERNAL_outlineArea(outlinePoints) < fcn_INTERNAL_outlineArea(fcn_VSkel_shapeAtCut(storedSkeleton, 0)));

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

%% TEST case: A square at cut 0 is the square itself
figNum = 20001;
titleString = sprintf('TEST case: A square at cut 0 is the square itself');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[storedSkeleton, squareCorners] = fcn_INTERNAL_storedSquare;
outlinePoints = fcn_VSkel_shapeAtCut(storedSkeleton, 0);
% One closed loop (first point repeated) and a NaN row
assert(isequal(size(outlinePoints), [6 2]));
assert(all(isnan(outlinePoints(6,:))));
assert(isequal(outlinePoints(1,:), outlinePoints(5,:)));
assert(max(max(abs(sortrows(outlinePoints(1:4,:)) - sortrows(squareCorners)))) < 1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A square at cut 0.5, worked by hand
figNum = 20002;
titleString = sprintf('TEST case: A square at cut 0.5, worked by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Every wall of the square from 0 to 2 moves in by 0.5: the square from
% 0.5 to 1.5, of area (2 - 2*0.5)^2 = 1
storedSkeleton = fcn_INTERNAL_storedSquare;
outlinePoints = fcn_VSkel_shapeAtCut(storedSkeleton, 0.5);
expectedCorners = [0.5 0.5; 1.5 0.5; 1.5 1.5; 0.5 1.5];
assert(isequal(size(outlinePoints), [6 2]));
assert(max(max(abs(sortrows(outlinePoints(1:4,:)) - sortrows(expectedCorners)))) < 1E-10);
assert(abs(fcn_INTERNAL_outlineArea(outlinePoints) - (2-2*0.5)^2) < 1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A negative cut is an error
figNum = 20003;
titleString = sprintf('TEST case: A negative cut is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% In normal mode and in fast mode: growing outward is another function's job
storedSkeleton = fcn_INTERNAL_storedSquare;
for figNumOption = {[], -1}
    flagErrored = false;
    try
        fcn_VSkel_shapeAtCut(storedSkeleton, -0.1, FigNum=figNumOption{1});
    catch errorInfo
        flagErrored = true;
        assert(strcmp(errorInfo.identifier, 'VSkel:shapeAtCutNegative'));
        assert(contains(errorInfo.message, 'negative'));
        assert(contains(errorInfo.message, 'fcn_VSkel_polytopeFirstOutwardCut'));
    end
    assert(flagErrored);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A cut at or past the end gives an empty outline
figNum = 20004;
titleString = sprintf('TEST case: A cut at or past the end gives an empty outline');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The square is a point from cut 1 on: a point has no outline. (Cut 1
% itself is left out: it is the last event, and a rounding of its time
% could put it in the stretch before, where the square has size 0.)
storedSkeleton = fcn_INTERNAL_storedSquare;
for thisCut = [1.5 10]
    outlinePoints = fcn_VSkel_shapeAtCut(storedSkeleton, thisCut);
    assert(isempty(outlinePoints));
    assert(size(outlinePoints,2)==2);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The area agrees with the shape built from the skeleton itself
figNum = 20005;
titleString = sprintf('TEST case: The area agrees with the shape built from the skeleton itself');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The same algorithm two ways: from the stored skeleton, and from
% vertexSkeleton directly (corners moved, edges chained into loops)
shapeNames = {'showcase floor plan', 'two rooms', 'L, unequal widths', 'single bush'};
for ith_shape = 1:numel(shapeNames)
    loops = fcn_VSkel_loadTestShape(shapeNames{ith_shape});
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
    storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton);
    testCuts = [0 0.1 0.3 0.6 0.9]*cut_distance(end);
    for thisCut = testCuts
        storedArea = fcn_INTERNAL_outlineArea(fcn_VSkel_shapeAtCut(storedSkeleton, thisCut));
        directArea = fcn_INTERNAL_directArea(cut_distance, vertexSkeleton, thisCut);
        assert(abs(storedArea - directArea) <= 1E-9*max(abs(directArea),1), ...
            'Shape ''%s'' at cut %g: areas %.12g and %.12g', shapeNames{ith_shape}, thisCut, storedArea, directArea);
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

storedSkeleton = fcn_INTERNAL_storedSquare;
outlinePoints = fcn_VSkel_shapeAtCut(storedSkeleton, 0.5, FigNum=[]);
assert(abs(fcn_INTERNAL_outlineArea(outlinePoints) - 1) < 1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Fast mode gives the same result as normal mode
loops = fcn_VSkel_loadTestShape('showcase floor plan');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
thisCut = 0.4*cut_distance(end);
outlineNormal = fcn_VSkel_shapeAtCut(storedSkeleton, thisCut, FigNum=[]);
outlineFast = fcn_VSkel_shapeAtCut(storedSkeleton, thisCut, FigNum=-1);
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
loops = fcn_VSkel_loadTestShape('showcase floor plan');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
thisCut = 0.4*cut_distance(end);

tic;
for ith_test = 1:Niterations
    outlinePoints = fcn_VSkel_shapeAtCut(storedSkeleton, thisCut, FigNum=[]);
end
slow_method = toc;

tic;
for ith_test = 1:Niterations
    outlinePoints = fcn_VSkel_shapeAtCut(storedSkeleton, thisCut, FigNum=-1);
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

%% BUG
% (none yet)

%% Fail conditions
if 1==0

    %% Fails because the cut is negative (growing outward is fcn_VSkel_polytopeFirstOutwardCut's job)
    storedSkeleton = fcn_INTERNAL_storedSquare;
    fcn_VSkel_shapeAtCut(storedSkeleton, -1);

    %% Fails because the cut is not one number
    storedSkeleton = fcn_INTERNAL_storedSquare;
    fcn_VSkel_shapeAtCut(storedSkeleton, [0.1 0.2]);

    %% Fails because the stored skeleton is missing a field
    fcn_VSkel_shapeAtCut(struct('Cuts', 0), 0.1);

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

%% fcn_INTERNAL_storedSquare
function [storedSkeleton, squareCorners] = fcn_INTERNAL_storedSquare
% The stored vertex skeleton of the square from (0,0) to (2,2), and its 4
% corners
squareCorners = [0 0; 2 0; 2 2; 0 2];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton({[squareCorners; squareCorners(1,:)]}, FigNum=-1);
storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
end % Ends fcn_INTERNAL_storedSquare

%% fcn_INTERNAL_directArea
function totalArea = fcn_INTERNAL_directArea(cut_distance, vertexSkeleton, thisCut)
% The area of the shape at the cut thisCut, built straight from the
% skeleton: the pieces of the last depth starting at or before the cut,
% each corner moved by the rest of the way, its edges chained into loops
thisDepth = find(cut_distance <= thisCut + 1E-12, 1, 'last');
totalArea = 0;
depthPieces = vertexSkeleton(thisDepth).polytope;
for ith_piece = 1:numel(depthPieces)
    thisPiece = depthPieces(ith_piece);
    if isempty(thisPiece.Faces)
        continue
    end
    movedVertices = thisPiece.Vertices + thisPiece.vector_direction_of_unit_cut*(thisCut - cut_distance(thisDepth));
    pieceLoops = fcn_VSkel_polytopeLoopsFromFaces(movedVertices, thisPiece.Faces, FigNum=-1);
    for ith_loop = 1:numel(pieceLoops)
        if size(pieceLoops{ith_loop},1) >= 4
            totalArea = totalArea + fcn_INTERNAL_signedArea(pieceLoops{ith_loop});
        end
    end
end
end % Ends fcn_INTERNAL_directArea

%% fcn_INTERNAL_outlineArea
function totalArea = fcn_INTERNAL_outlineArea(outlinePoints)
% The area inside the loops of an outline (NaN rows between loops): the
% signed areas of all its loops added up (outer loops counter-clockwise
% count plus, holes clockwise count minus)
totalArea = 0;
loopBreaks = [0; find(isnan(outlinePoints(:,1))); size(outlinePoints,1)+1];
for ith_loop = 1:numel(loopBreaks)-1
    thisLoop = outlinePoints(loopBreaks(ith_loop)+1:loopBreaks(ith_loop+1)-1, :);
    if size(thisLoop,1) >= 4
        totalArea = totalArea + fcn_INTERNAL_signedArea(thisLoop);
    end
end
end % Ends fcn_INTERNAL_outlineArea

%% fcn_INTERNAL_signedArea
function loopArea = fcn_INTERNAL_signedArea(thisLoop)
% A closed loop's area (shoelace formula): plus when counter-clockwise,
% minus when clockwise
loopArea = 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
end % Ends fcn_INTERNAL_signedArea
