% script_test_fcn_VSkel_decomposeToConvex.m
% tests fcn_VSkel_decomposeToConvex.m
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

%% DEMO case: A long map of rooms and hallways, cut into convex pieces
figNum = 10001;
titleString = sprintf('DEMO case: A long map of rooms and hallways, cut into convex pieces');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The shape: a closed loop, or a cell array of them
loops = fcn_VSkel_loadTestShape('rooms and hallways', Seed=1, NumRooms=5);

% The call, exactly as you would type it:
%   loops    - the shape
%   CutStyle - how the cuts run: 'paths', 'bisectors', 'walls' or 'pairs'
%   FigNum   - the figure to plot the pieces in
decomposition = fcn_VSkel_decomposeToConvex(loops, CutStyle='pairs', FigNum=figNum);

% The corners of the first piece, as a closed loop
firstPiece = decomposition.Pieces(1).Vertices;

% For automatic testing only: check the results
fcn_INTERNAL_checkPieces(decomposition, 'demo');
assert(isequal(firstPiece(1,:), firstPiece(end,:)));
assert(strcmp(decomposition.CutStyle,'pairs'));

% Make sure plot opened up
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(figHandle));
assert(~isempty(findobj(figHandle,'Type','patch')));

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

%% TEST case: An L in every style, worked by hand
figNum = 20001;
titleString = sprintf('TEST case: An L in every style, worked by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% One inward corner, (2,1), so two pieces. Its path runs to the corner's
% opposite, (1,0). Along a wall, the shorter way is straight down to (2,0)
ell = [0 0; 6 0; 6 1; 2 1; 2 5; 0 5; 0 0];
expectedEnds = {'paths',[1 0]; 'bisectors',[1 0]; 'walls',[2 0]; 'pairs',[1 0]};
for ith_style = 1:4
    decomposition = fcn_VSkel_decomposeToConvex(ell, CutStyle=expectedEnds{ith_style,1});
    assert(numel(decomposition.Pieces)==2);
    assert(max(abs(decomposition.Cuts - [2 1 expectedEnds{ith_style,2}])) < 1E-9);
    assert(isequal(decomposition.Pieces(1).Neighbors,2) && isequal(decomposition.Pieces(2).Neighbors,1));
    assert(sum(decomposition.Pieces(1).EdgeWall==0)==1);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Two inward corners that one cut serves, and a convex shape
figNum = 20002;
titleString = sprintf('TEST case: Two inward corners that one cut serves, and a convex shape');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Two rooms joined by a neck: two cuts across the neck give three pieces
decomposition = fcn_VSkel_decomposeToConvex(fcn_VSkel_loadTestShape('two rooms'), CutStyle='pairs');
assert(numel(decomposition.Pieces)==3 && size(decomposition.Cuts,1)==2);

% A convex shape is its own only piece; a point has none
decomposition = fcn_VSkel_decomposeToConvex([0 0; 2 0; 2 2; 0 2; 0 0]);
assert(isscalar(decomposition.Pieces) && isempty(decomposition.Cuts));
assert(isempty(fcn_VSkel_decomposeToConvex([3 4; 3 4]).Pieces));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Every test shape, in every style: convex pieces that fill the shape
figNum = 20003;
titleString = sprintf('TEST case: Every test shape, in every style: convex pieces that fill the shape');
fprintf(1,'Figure %.0f: %s (about 5 s)\n',figNum, titleString);
figure(figNum); close(figNum);

shapeNames = fcn_VSkel_loadTestShape('list');
warningState = warning('off','all'); % some shapes are cleaned up, with a warning
Nchecked = 0;
for ith_shape = 1:numel(shapeNames)
    seeds = 1;
    if startsWith(shapeNames{ith_shape},'random') || startsWith(shapeNames{ith_shape},'rooms')
        seeds = 1:5;
    end
    for seed = seeds
        loops = fcn_VSkel_loadTestShape(shapeNames{ith_shape}, Seed=seed);
        for cutStyle = {'paths','bisectors','walls','pairs'}
            decomposition = fcn_VSkel_decomposeToConvex(loops, CutStyle=cutStyle{1}, FigNum=-1);
            fcn_INTERNAL_checkPieces(decomposition, sprintf('%s, seed %d, %s', shapeNames{ith_shape}, seed, cutStyle{1}));
            Nchecked = Nchecked + 1;
        end
    end
end
warning(warningState);
fprintf(1,'Decompositions checked: %d\n',Nchecked);
assert(Nchecked > 300);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Wrong inputs are errors
figNum = 20004;
titleString = sprintf('TEST case: Wrong inputs are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

ell = [0 0; 6 0; 6 1; 2 1; 2 5; 0 5; 0 0];
badCalls = {@() fcn_VSkel_decomposeToConvex(ell, CutStyle='diagonal'), @() fcn_VSkel_decomposeToConvex([ell zeros(7,1)])};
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

loops = fcn_VSkel_loadTestShape('drawn horse');
decomposition = fcn_VSkel_decomposeToConvex(loops, FigNum=[]);
assert(numel(decomposition.Pieces)==30);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

loops = fcn_VSkel_loadTestShape('drawn horse');
decomposition = fcn_VSkel_decomposeToConvex(loops, FigNum=[]);
assert(isequal(decomposition, fcn_VSkel_decomposeToConvex(loops, FigNum=-1)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum); close(figNum);

Niterations = 20;
loops = fcn_VSkel_loadTestShape('drawn horse');
tic;
for ith_test = 1:Niterations
    fcn_VSkel_decomposeToConvex(loops, FigNum=[]);
end
slow_method = toc;
tic;
for ith_test = 1:Niterations
    fcn_VSkel_decomposeToConvex(loops, FigNum=-1);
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

    %% Fails because there is no such style
    fcn_VSkel_decomposeToConvex([0 0; 2 0; 2 2; 0 2; 0 0], CutStyle='diagonal');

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

%% fcn_INTERNAL_checkPieces
function fcn_INTERNAL_checkPieces(decomposition, label)
% Every piece is closed, counter-clockwise and convex; their areas add up to
% the shape's; every edge is on the wall it names; neighbours name each other
shapeSize = decomposition.FirstStep.Size;
walls = decomposition.FirstStep;
totalArea = 0;
for ith_piece = 1:numel(decomposition.Pieces)
    piece = decomposition.Pieces(ith_piece);
    steps = diff(piece.Vertices,1,1);
    assert(isequal(piece.Vertices(1,:), piece.Vertices(end,:)) && size(steps,1)==numel(piece.EdgeWall), '%s: piece %d is not closed', label, ith_piece);
    steps = steps./vecnorm(steps,2,2);
    nextSteps = steps([2:end 1],:);
    turns = atan2(steps(:,1).*nextSteps(:,2) - steps(:,2).*nextSteps(:,1), sum(steps.*nextSteps,2));
    assert(all(turns > -1E-6) && abs(sum(turns) - 2*pi) < 1E-6, '%s: piece %d is not convex', label, ith_piece);
    for ith_edge = find(piece.EdgeWall>0)'
        wall = piece.EdgeWall(ith_edge);
        offWall = (piece.Vertices(ith_edge:ith_edge+1,:) - walls.Start(wall,:))*walls.Normal(wall,:)';
        assert(max(abs(offWall)) < 1E-7*shapeSize, '%s: piece %d, edge %d is not on its wall', label, ith_piece, ith_edge);
    end
    for neighbor = piece.Neighbors'
        assert(ismember(ith_piece, decomposition.Pieces(neighbor).Neighbors), '%s: pieces %d and %d', label, ith_piece, neighbor);
    end
    totalArea = totalArea + fcn_INTERNAL_area(piece.Vertices);
end
shapeArea = sum([0 cellfun(@fcn_INTERNAL_area, walls.Loops)]);
assert(abs(totalArea - shapeArea) <= 1E-9*shapeSize^2, '%s: the pieces do not fill the shape', label);
end % Ends fcn_INTERNAL_checkPieces

%% fcn_INTERNAL_area
function loopArea = fcn_INTERNAL_area(thisLoop)
% A closed loop's area: plus when counter-clockwise, minus when clockwise
thisLoop = thisLoop - thisLoop(1,:);
loopArea = 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
end % Ends fcn_INTERNAL_area
