% script_test_fcn_VSkel_movingCornersFromLoops.m
% tests fcn_VSkel_movingCornersFromLoops.m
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

%% DEMO case: The moving corners of a map of rooms and hallways
figNum = 10001;
titleString = sprintf('DEMO case: The moving corners of a map of rooms and hallways');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The map: 12 rooms joined by hallways
loops = fcn_VSkel_loadTestShape('rooms and hallways', Seed=1, NumRooms=12);

% The call, exactly as you would type it:
%   loops  - the outline and its holes, each a closed loop of xy points
%   FigNum - the figure to plot the corners' paths in
movingCorners = fcn_VSkel_movingCornersFromLoops(loops, FigNum=figNum);

% The first corner: where it starts, and where it is when it is gone
firstStart = movingCorners.Start(1,:);
firstEnd   = firstStart + movingCorners.Direction(1,:)*(movingCorners.EndCut(1) - movingCorners.StartCut(1));

% For automatic testing only: check the results
assert(isequal(size(firstStart),[1 2]) && isequal(size(firstEnd),[1 2]));
assert(all(movingCorners.EndCut > movingCorners.StartCut));
Ncorners = sum(cellfun(@(oneLoop) size(oneLoop,1)-1, movingCorners.Loops));
assert(sum(movingCorners.StartCut==0) == Ncorners); % every corner of the map starts at a cut of 0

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

% Four corners, from a cut of 0 to 1, when they meet in the middle
movingCorners = fcn_VSkel_movingCornersFromLoops([0 0; 2 0; 2 2; 0 2; 0 0]);
[starts, order] = sortrows(movingCorners.Start);
assert(max(abs(starts - [0 0; 0 2; 2 0; 2 2]),[],'all') < 1E-9);
assert(max(abs(movingCorners.Direction(order,:) - [1 1; 1 -1; -1 1; -1 -1]),[],'all') < 1E-9);
assert(max(abs(movingCorners.StartCut)) < 1E-9 && max(abs(movingCorners.EndCut - 1)) < 1E-9);
assert(size(movingCorners.Line.Normal,1)==4 && isempty(movingCorners.Segment.StartCut));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A rectangle leaves a segment, worked by hand
figNum = 20002;
titleString = sprintf('TEST case: A rectangle leaves a segment, worked by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% At a cut of 1 the long walls meet: a segment from (1,1) to (3,1), which
% shrinks to its middle at a cut of 2
movingCorners = fcn_VSkel_movingCornersFromLoops([0 0; 4 0; 4 2; 0 2; 0 0]);
assert(numel(movingCorners.StartCut)==4 && max(abs(movingCorners.EndCut - 1)) < 1E-9);
segment = movingCorners.Segment;
assert(isscalar(segment.StartCut) && abs(segment.StartCut - 1) < 1E-9 && abs(segment.EndCut - 2) < 1E-9);
assert(max(abs(sortrows([segment.Start; segment.End]) - [1 1; 3 1]),[],'all') < 1E-9);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The list grows with the corners, not with their square
figNum = 20003;
titleString = sprintf('TEST case: The list grows with the corners, not with their square');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

rowsPerCorner = zeros(1,2);
for ith_map = 1:2
    loops = fcn_VSkel_loadTestShape('rooms and hallways', Seed=1, NumRooms=10*4^(ith_map-1));
    movingCorners = fcn_VSkel_movingCornersFromLoops(loops);
    Ncorners = sum(cellfun(@(oneLoop) size(oneLoop,1)-1, movingCorners.Loops));
    rowsPerCorner(ith_map) = (numel(movingCorners.StartCut) + numel(movingCorners.Segment.StartCut))/Ncorners;
end
assert(all(rowsPerCorner<3) && rowsPerCorner(2) < 1.2*rowsPerCorner(1)); % 40 rooms against 10

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A hallway joins the middle of its room, worked by hand
figNum = 20005;
titleString = sprintf('TEST case: A hallway joins the middle of its room, worked by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A 4 x 4 room with a hallway 1 wide to its right, from y = 1 to 2. The
% hallway closes at a cut of 0.5, on the room's right wall, at (3.5, 1.5). That
% wall is then straight, and the place goes on with it, to the left, until the
% corner from (4,0) passes, at (2.5, 1.5): a cut of 1.5
movingCorners = fcn_VSkel_movingCornersFromLoops([0 0; 4 0; 4 1; 10 1; 10 2; 4 2; 4 4; 0 4; 0 0]);
onWall = find(movingCorners.OnStraightWall);
assert(isscalar(onWall) && movingCorners.Lines(onWall,1)==movingCorners.Lines(onWall,2));
assert(max(abs(movingCorners.Start(onWall,:) - [3.5 1.5])) < 1E-9 && max(abs(movingCorners.Direction(onWall,:) - [-1 0])) < 1E-9);
assert(abs(movingCorners.StartCut(onWall) - 0.5) < 1E-9 && abs(movingCorners.EndCut(onWall) - 1.5) < 1E-9);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Wrong inputs are errors
figNum = 20004;
titleString = sprintf('TEST case: Wrong inputs are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

badInputs = {[], {}, [0 0 0; 1 0 0; 1 1 0; 0 0 0], 'square'};
for ith_input = 1:numel(badInputs)
    errorFound = '';
    try
        fcn_VSkel_movingCornersFromLoops(badInputs{ith_input});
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

loops = fcn_VSkel_loadTestShape('showcase floor plan');
movingCorners = fcn_VSkel_movingCornersFromLoops(loops, FigNum=[]);
assert(~isempty(movingCorners.StartCut));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

loops = fcn_VSkel_loadTestShape('showcase floor plan');
assert(isequal(fcn_VSkel_movingCornersFromLoops(loops), fcn_VSkel_movingCornersFromLoops(loops, FigNum=-1)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum); close(figNum);

Niterations = 10;
loops = fcn_VSkel_loadTestShape('showcase floor plan');
tic;
for ith_test = 1:Niterations
    fcn_VSkel_movingCornersFromLoops(loops, FigNum=[]);
end
slow_method = toc;
tic;
for ith_test = 1:Niterations
    fcn_VSkel_movingCornersFromLoops(loops, FigNum=-1);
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

    %% Fails because the shape has three columns
    fcn_VSkel_movingCornersFromLoops([0 0 0; 1 0 0; 1 1 0; 0 0 0]);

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

% (none)
