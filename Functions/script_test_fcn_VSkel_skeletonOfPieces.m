% script_test_fcn_VSkel_skeletonOfPieces.m
% tests fcn_VSkel_skeletonOfPieces.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write (VertexSkeleton W062, Q207)
% - TEST 20006: which paths of the pieces' own skeletons may be kept
%   % (VertexSkeleton W064, T021)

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

%% DEMO case: The skeleton of a horse, from its convex pieces
figNum = 10001;
titleString = sprintf('DEMO case: The skeleton of a horse, from its convex pieces');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The shape, cut into convex pieces
loops = fcn_VSkel_loadTestShape('drawn horse');
decomposition = fcn_VSkel_decomposeToConvex(loops, CutStyle='pairs');

% The call, exactly as you would type it:
%   decomposition - what fcn_VSkel_decomposeToConvex gave
%   FigNum        - the figure to plot the skeleton in
skeletonPaths = fcn_VSkel_skeletonOfPieces(decomposition, FigNum=figNum);

% The first path: from where to where, and from which cut to which cut
firstPath = [skeletonPaths.Start(1,:) skeletonPaths.End(1,:)];
firstCuts = [skeletonPaths.StartCut(1) skeletonPaths.EndCut(1)];

% For automatic testing only: check the results
assert(isequal(size(firstPath),[1 4]) && isequal(size(firstCuts),[1 2]));
assert(fcn_INTERNAL_difference(loops, skeletonPaths) < 1E-8);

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

%% TEST case: A square, worked by hand
figNum = 20001;
titleString = sprintf('TEST case: A square, worked by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% One piece, its own four walls: four paths from the corners to the middle
skeletonPaths = fcn_VSkel_skeletonOfPieces(fcn_VSkel_decomposeToConvex([0 0; 2 0; 2 2; 0 2; 0 0]));
assert(numel(skeletonPaths.Piece)==4 && skeletonPaths.NwallsOfPiece==4);
assert(abs(sum(vecnorm(skeletonPaths.End - skeletonPaths.Start,2,2)) - 4*sqrt(2)) < 1E-9);
assert(abs(max([skeletonPaths.StartCut; skeletonPaths.EndCut]) - 1) < 1E-9);
assert(abs(min([skeletonPaths.StartCut; skeletonPaths.EndCut])) < 1E-9);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The three ways to glue, on an L and on a horse
figNum = 20002;
titleString = sprintf('TEST case: The three ways to glue, on an L and on a horse');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Each piece's own walls are enough on the L, not on the horse; the pieces'
% own skeletons are wrong on both
ell = [0 0; 6 0; 6 1; 2 1; 2 5; 0 5; 0 0];
decompositionEll = fcn_VSkel_decomposeToConvex(ell);
assert(fcn_INTERNAL_difference({ell}, fcn_VSkel_skeletonOfPieces(decompositionEll, GlueStyle='walls')) < 1E-9);
assert(fcn_INTERNAL_difference({ell}, fcn_VSkel_skeletonOfPieces(decompositionEll, GlueStyle='separate')) > 1E-2);
horse = fcn_VSkel_loadTestShape('drawn horse');
decompositionHorse = fcn_VSkel_decomposeToConvex(horse);
assert(fcn_INTERNAL_difference(horse, fcn_VSkel_skeletonOfPieces(decompositionHorse, GlueStyle='reach')) < 1E-8);
assert(fcn_INTERNAL_difference(horse, fcn_VSkel_skeletonOfPieces(decompositionHorse, GlueStyle='walls')) > 1E-2);

% 'separate' is each piece's own skeleton: the same as the library finds for
% that piece alone
separatePaths = fcn_VSkel_skeletonOfPieces(decompositionHorse, GlueStyle='separate');
for ith_piece = [1 10 20]
    isHere = separatePaths.Piece==ith_piece;
    onePiece.Start = separatePaths.Start(isHere,:);       onePiece.End = separatePaths.End(isHere,:);
    onePiece.StartCut = separatePaths.StartCut(isHere,:); onePiece.EndCut = separatePaths.EndCut(isHere,:);
    assert(fcn_INTERNAL_difference({decompositionHorse.Pieces(ith_piece).Vertices}, onePiece) < 1E-8);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The library's skeleton, for every test shape and every way to cut it
figNum = 20003;
titleString = sprintf('TEST case: The library''s skeleton, for every test shape and every way to cut it');
fprintf(1,'Figure %.0f: %s (about 10 s)\n',figNum, titleString);
figure(figNum); close(figNum);

% Two separate methods: this function never looks for an event
shapeNames = fcn_VSkel_loadTestShape('list');
warningState = warning('off','all'); % some shapes are cleaned up, with a warning
Ncompared = 0;
for ith_shape = 1:numel(shapeNames)
    if any(strcmp(shapeNames{ith_shape}, {'single point','single line'}))
        continue
    end
    seeds = 1;
    if startsWith(shapeNames{ith_shape},'random') || startsWith(shapeNames{ith_shape},'rooms')
        seeds = 1:3;
    end
    for seed = seeds
        loops = fcn_VSkel_loadTestShape(shapeNames{ith_shape}, Seed=seed);
        libraryRows = fcn_INTERNAL_libraryPaths(loops);
        for cutStyle = {'paths','bisectors','walls','pairs'}
            skeletonPaths = fcn_VSkel_skeletonOfPieces(fcn_VSkel_decomposeToConvex(loops, CutStyle=cutStyle{1}, FigNum=-1), FigNum=-1);
            difference = fcn_INTERNAL_differenceOf(libraryRows, skeletonPaths);
            assert(difference < 1E-7, '%s, seed %d, %s: the skeletons differ by %g of the size', shapeNames{ith_shape}, seed, cutStyle{1}, difference);
            Ncompared = Ncompared + 1;
        end
    end
end
warning(warningState);
fprintf(1,'Skeletons compared: %d\n',Ncompared);
assert(Ncompared > 250);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: On a long map, only the walls nearby count
figNum = 20004;
titleString = sprintf('TEST case: On a long map, only the walls nearby count');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

wallsCounted = zeros(1,2);
for ith_map = 1:2
    loops = fcn_VSkel_loadTestShape('rooms and hallways', Seed=1, NumRooms=5*ith_map^2);
    skeletonPaths = fcn_VSkel_skeletonOfPieces(fcn_VSkel_decomposeToConvex(loops));
    wallsCounted(ith_map) = mean(skeletonPaths.NwallsOfPiece);
end
assert(wallsCounted(2) < 1.3*wallsCounted(1)); % 20 rooms against 5

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Wrong inputs are errors
figNum = 20005;
titleString = sprintf('TEST case: Wrong inputs are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

ell = [0 0; 6 0; 6 1; 2 1; 2 5; 0 5; 0 0];
decompositionEll = fcn_VSkel_decomposeToConvex(ell);
badCalls = {@() fcn_VSkel_skeletonOfPieces(ell), @() fcn_VSkel_skeletonOfPieces(decompositionEll, GlueStyle='paste')};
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

%% TEST case: Which paths of the pieces' own skeletons may be kept
figNum = 20006;
titleString = sprintf('TEST case: Which paths of the pieces'' own skeletons may be kept');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Cut along the corners' paths, a piece's own path between two real walls is
% a path of the whole shape too. Cut along the walls, that is not so: the L
% cut that way has such a path that is wrong
shapeNames = fcn_VSkel_loadTestShape('list');
Nkept = 0;
warningState = warning('off','all'); % some shapes are cleaned up, with a warning
for ith_shape = 1:numel(shapeNames)
    if any(strcmp(shapeNames{ith_shape}, {'single point','single line'}))
        continue
    end
    decomposition = fcn_VSkel_decomposeToConvex(fcn_VSkel_loadTestShape(shapeNames{ith_shape}, Seed=2), CutStyle='paths', FigNum=-1);
    offBy = fcn_INTERNAL_keptOffBy(decomposition);
    assert(offBy < 1E-7, '%s: a kept path is off by %g of the size', shapeNames{ith_shape}, offBy);
    Nkept = Nkept + 1;
end
warning(warningState);
assert(Nkept > 50);
ell = [0 0; 6 0; 6 2.5; 3 2.5; 3 6; 0 6; 0 0];
assert(fcn_INTERNAL_keptOffBy(fcn_VSkel_decomposeToConvex(ell, CutStyle='walls')) > 1E-2);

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

decompositionHorse = fcn_VSkel_decomposeToConvex(fcn_VSkel_loadTestShape('drawn horse'));
skeletonPaths = fcn_VSkel_skeletonOfPieces(decompositionHorse, FigNum=[]);
assert(~isempty(skeletonPaths.Piece));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

decompositionHorse = fcn_VSkel_decomposeToConvex(fcn_VSkel_loadTestShape('drawn horse'));
skeletonPaths = fcn_VSkel_skeletonOfPieces(decompositionHorse);
assert(isequal(skeletonPaths, fcn_VSkel_skeletonOfPieces(decompositionHorse, FigNum=-1)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum); close(figNum);

Niterations = 10;
decompositionHorse = fcn_VSkel_decomposeToConvex(fcn_VSkel_loadTestShape('drawn horse'));
tic;
for ith_test = 1:Niterations
    fcn_VSkel_skeletonOfPieces(decompositionHorse, FigNum=[]);
end
slow_method = toc;
tic;
for ith_test = 1:Niterations
    fcn_VSkel_skeletonOfPieces(decompositionHorse, FigNum=-1);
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

%% BUG case: a piece that only one pair of walls' line crosses
figNum = 90001;
titleString = sprintf('BUG case: a piece that only one pair of walls'' line crosses');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A first draft stopped here: with one line, MATLAB gave its parts as a row
loops = fcn_VSkel_loadTestShape('random star', Seed=1014);
decomposition = fcn_VSkel_decomposeToConvex(loops, CutStyle='bisectors');
assert(fcn_INTERNAL_difference(loops, fcn_VSkel_skeletonOfPieces(decomposition)) < 1E-9);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Fail conditions
if 1==0

    %% Fails because the shape was not cut into pieces first
    fcn_VSkel_skeletonOfPieces([0 0; 2 0; 2 2; 0 2; 0 0]);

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

%% fcn_INTERNAL_keptOffBy
function offBy = fcn_INTERNAL_keptOffBy(decomposition)
% How far the pieces' own paths between two real walls lie from the skeleton
% of the whole shape, as a share of its size
wholePaths = fcn_VSkel_skeletonOfPieces(decomposition, GlueStyle='reach');
ownPaths = fcn_VSkel_skeletonOfPieces(decomposition, GlueStyle='separate');
isKept = all(ownPaths.Walls>0,2);
keptRows  = [ownPaths.Start(isKept,:) ownPaths.StartCut(isKept) ownPaths.End(isKept,:) ownPaths.EndCut(isKept)];
wholeRows = [wholePaths.Start wholePaths.StartCut wholePaths.End wholePaths.EndCut];
offBy = fcn_INTERNAL_farthest(keptRows, wholeRows)/decomposition.FirstStep.Size;
end % Ends fcn_INTERNAL_keptOffBy

%% fcn_INTERNAL_difference
function difference = fcn_INTERNAL_difference(loops, skeletonPaths)
% How far these paths are from the library's skeleton of the loops, as a
% share of the shape's size
difference = fcn_INTERNAL_differenceOf(fcn_INTERNAL_libraryPaths(loops), skeletonPaths);
end % Ends fcn_INTERNAL_difference

%% fcn_INTERNAL_libraryPaths
function rows = fcn_INTERNAL_libraryPaths(loops)
% The library's skeleton as rows of [x1 y1 cut1 x2 y2 cut2]. Left out: points
% it keeps in the middle of a straight wall after a split, which are no
% corner and move straight ahead
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
rows = zeros(0,6);
for ith_depth = 1:numel(cut_distance)-1
    thisStep = cut_distance(ith_depth+1) - cut_distance(ith_depth);
    for ith_polytope = 1:numel(vertexSkeleton(ith_depth).polytope)
        thisPolytope = vertexSkeleton(ith_depth).polytope(ith_polytope);
        vertices = thisPolytope.Vertices;
        moves = thisPolytope.vector_direction_of_unit_cut;
        if isempty(vertices) || isempty(moves)
            continue
        end
        keep = true(size(vertices,1),1);
        faces = thisPolytope.Faces;
        middles = vertices + 0.5*thisStep*moves;
        for ith_vertex = 1:size(vertices,1)*(size(vertices,1)>2)
            before = faces(faces(:,2)==ith_vertex,1);
            after  = faces(faces(:,1)==ith_vertex,2);
            if isscalar(before) && isscalar(after)
                stepIn  = middles(ith_vertex,:) - middles(before,:);
                stepOut = middles(after,:) - middles(ith_vertex,:);
                keep(ith_vertex) = ~(abs(stepIn(1)*stepOut(2) - stepIn(2)*stepOut(1)) < 1E-9*norm(stepIn)*norm(stepOut) && stepIn*stepOut' > 0);
            end
        end
        keep = keep & vecnorm(moves,2,2)>0;
        Nkept = sum(keep);
        rows = [rows; vertices(keep,:) cut_distance(ith_depth)*ones(Nkept,1) ...
            vertices(keep,:)+thisStep*moves(keep,:) cut_distance(ith_depth+1)*ones(Nkept,1)]; %#ok<AGROW>
    end
end
end % Ends fcn_INTERNAL_libraryPaths

%% fcn_INTERNAL_differenceOf
function difference = fcn_INTERNAL_differenceOf(libraryRows, skeletonPaths)
% The farthest that a point of either skeleton lies from the other, as a
% share of the size: in place, and (off the lines that parallel walls leave)
% in the cut at which the corner is there
pieceRows = [skeletonPaths.Start skeletonPaths.StartCut skeletonPaths.End skeletonPaths.EndCut];
allPoints = [libraryRows(:,1:2); libraryRows(:,4:5)];
shapeSize = max(max(allPoints,[],1) - min(allPoints,[],1));
difference = max(fcn_INTERNAL_farthest(libraryRows, pieceRows), fcn_INTERNAL_farthest(pieceRows, libraryRows))/shapeSize;

% The cuts: on a path of the pieces with a rising cut, the library's corner
% that passes the same place in the same direction has the same cut
rises = abs(pieceRows(:,6)-pieceRows(:,3)) > 1E-6*shapeSize;
middles = 0.5*(pieceRows(rises,1:3) + pieceRows(rises,4:6));
for ith_middle = 1:size(middles,1)
    steps = libraryRows(:,4:5) - libraryRows(:,1:2);
    share = sum((middles(ith_middle,1:2) - libraryRows(:,1:2)).*steps,2)./max(sum(steps.^2,2),realmin);
    share = max(0,min(1,share));
    isHere = vecnorm(libraryRows(:,1:2) + share.*steps - middles(ith_middle,1:2),2,2) < 1E-7*shapeSize;
    cutsHere = libraryRows(isHere,3) + share(isHere).*(libraryRows(isHere,6) - libraryRows(isHere,3));
    difference = max(difference, min([abs(cutsHere - middles(ith_middle,3)); inf])/shapeSize);
end
end % Ends fcn_INTERNAL_differenceOf

%% fcn_INTERNAL_farthest
function distance = fcn_INTERNAL_farthest(rows, otherRows)
% How far the points along these paths can be from the other paths
shares = [0.02 0.3 0.7 0.98];
points = zeros(0,2);
for share = shares
    points = [points; rows(:,1:2) + share*(rows(:,4:5) - rows(:,1:2))]; %#ok<AGROW>
end
nearest = inf(size(points,1),1);
for ith_row = 1:size(otherRows,1)
    thisStep = otherRows(ith_row,4:5) - otherRows(ith_row,1:2);
    share = (points - otherRows(ith_row,1:2))*thisStep'/max(thisStep*thisStep',realmin);
    share = max(0,min(1,share));
    nearest = min(nearest, vecnorm(points - otherRows(ith_row,1:2) - share.*thisStep,2,2));
end
distance = max([nearest; 0]);
end % Ends fcn_INTERNAL_farthest
