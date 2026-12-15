% script_test_fcn_VSkel_polytopeCleanLoops.m
% tests fcn_VSkel_polytopeCleanLoops.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the code (VertexSkeleton W010 part 2, Q023 A, Q026 A)
% - TEST cases 20005 and 20006: the quick checks of Q036 A (repeated
%   % vertices, vertices on a straight wall, a single clockwise loop);
%   % TEST 20004 also has a hole touching the outline at one point
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - BUG case 90001: a loop that crosses itself is repaired with a warning
%   % (VertexSkeleton B026, Q062 A)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST cases for lines no test ran (coverage, VertexSkeleton W014):
%   % 20007 (wrong loops are errors), 20008 (loops with no area: a point,
%   % and a spike that doubles back), 20009 (the warnings name many
%   % crossings and several loops touched; a hole touching an inward
%   % corner), all worked out by hand, and 20010 (the plot shows holes in
%   % red)

% TO-DO:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu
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
% Checks that need captured output (evalc) or hidden setup go in the TEST
% cases below, never here.

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: A hole that crosses the outline becomes a notch
figNum = 10001;
titleString = sprintf('DEMO case: A hole that crosses the outline becomes a notch');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The shape: a 10 x 6 rectangle (counter-clockwise), and a "hole"
% (clockwise) that runs out through the bottom wall. Each loop is closed:
% its first corner is repeated at the end.
loops = {[0 0; 10 0; 10 6; 0 6; 0 0], [4 -1; 4 3; 6 3; 6 -1; 4 -1]};

% For automatic testing only: the clean-up warns (as it should); keep the
% test output clean
warningState = warning('off','VSkel:holeNotInside');

% The call, exactly as you would type it:
%   loops  - the loops of the shape, defined above
%   FigNum - the figure to plot into (leave it out for no plot)
[cleanLoops, loopInfo] = fcn_VSkel_polytopeCleanLoops(loops, FigNum=figNum);

% For automatic testing only: put the warning back as it was
warning(warningState);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(iscell(cleanLoops));
assert(isstruct(loopInfo));
assert(loopInfo.FlagCleaned);

% One loop is left, the outline with a notch: area 60 - 2*3 = 54
assert(isscalar(cleanLoops));
assert(abs(fcn_INTERNAL_signedArea(cleanLoops{1}) - 54)<1E-10);

% Make sure plot opened up: this case's figure has axes in it. (Do not
% check gcf: in hidden runs MATLAB can make an earlier figure current.)
assert(~isempty(findobj(figHandle,'Type','axes')));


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

%% TEST case: A hole wholly inside the shape: the loops are not changed
figNum = 20001;
titleString = sprintf('TEST case: A hole wholly inside the shape: the loops are not changed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The ring of the design's section 2
loops = {[0 0; 10 0; 10 5; 0 5; 0 0], [4 1; 4 4; 6 4; 6 1; 4 1]};
lastwarn('');
[cleanLoops, loopInfo] = fcn_VSkel_polytopeCleanLoops(loops);
[~, warningIdentifier] = lastwarn;
assert(~strcmp(warningIdentifier,'VSkel:holeNotInside'));
assert(~loopInfo.FlagCleaned);
assert(isequal(cleanLoops, loops(:)));
assert(isequal(loopInfo.PieceOfLoop, [1; 1]));
assert(isequal(loopInfo.IsHole, [false; true]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Loops in any order are grouped into pieces, each outer loop with its holes
figNum = 20002;
titleString = sprintf('TEST case: Loops in any order are grouped into pieces, each outer loop with its holes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Two separate rooms, each with a hole; the holes given after both rooms,
% in the other order
roomA = [0 0; 10 0; 10 5; 0 5; 0 0];
roomB = [20 0; 30 0; 30 5; 20 5; 20 0];
holeInA = [4 1; 4 4; 6 4; 6 1; 4 1];
holeInB = [24 1; 24 4; 26 4; 26 1; 24 1];
[cleanLoops, loopInfo] = fcn_VSkel_polytopeCleanLoops({roomA, roomB, holeInB, holeInA});
assert(~loopInfo.FlagCleaned);
assert(isequal(cleanLoops, {roomA; holeInA; roomB; holeInB}));
assert(isequal(loopInfo.PieceOfLoop, [1; 1; 2; 2]));
assert(isequal(loopInfo.IsHole, [false; true; false; true]));

% An island inside a hole is a piece of its own, and not an error
outer  = [0 0; 10 0; 10 10; 0 10; 0 0];
hole   = [2 2; 2 8; 8 8; 8 2; 2 2];
island = [4 4; 6 4; 6 6; 4 6; 4 4];
[cleanLoops, loopInfo] = fcn_VSkel_polytopeCleanLoops({outer, hole, island});
assert(~loopInfo.FlagCleaned);
assert(isequal(cleanLoops, {outer; hole; island}));
assert(isequal(loopInfo.PieceOfLoop, [1; 1; 2]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A counter-clockwise loop inside an outer loop is an error (Q023 A)
figNum = 20003;
titleString = sprintf('TEST case: A counter-clockwise loop inside an outer loop is an error (Q023 A)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

loops = {[0 0; 10 0; 10 5; 0 5; 0 0], [2 2; 8 2; 8 3; 2 3; 2 2]};
errorIdentifier = '';
errorMessage = '';
try
    fcn_VSkel_polytopeCleanLoops(loops);
catch thisError
    errorIdentifier = thisError.identifier;
    errorMessage = thisError.message;
end
assert(strcmp(errorIdentifier,'VSkel:holeWrongDirection'));
assert(contains(errorMessage,'Loop 2'));
assert(contains(errorMessage,'clockwise'));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The five kinds of hole not wholly inside the shape (design section 7)
figNum = 20004;
titleString = sprintf('TEST case: The five kinds of hole not wholly inside the shape (design section 7)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Each case: its name, its loops (the 10 x 6 rectangle and one or two
% "holes"), and what it must become, worked out by hand: the number of
% pieces, the number of loops, the number of holes, and the total area
outer = [0 0; 10 0; 10 6; 0 6; 0 0];
casesToTest = {
    'a cutaway (crosses the outline)',   {outer, [4 -1; 4 3; 6 3; 6 -1; 4 -1]},                 1, 1, 0, 54;
    'a hole that cuts right through',    {outer, [4 -1; 4 7; 6 7; 6 -1; 4 -1]},                 2, 2, 0, 48;
    'a hole outside the shape',          {outer, [12 1; 12 3; 14 3; 14 1; 12 1]},               1, 1, 0, 60;
    'holes that overlap',                {outer, [2 2; 2 4; 5 4; 5 2; 2 2], [4 2; 4 4; 7 4; 7 2; 4 2]}, 1, 2, 1, 50;
    'a hole that touches the outline',   {outer, [4 0; 4 3; 6 3; 6 0; 4 0]},                    1, 1, 0, 54;
    'a hole that touches it at a point', {outer, [5 0; 4 2; 6 2; 5 0]},                         1, 1, 0, 58;
    'a hole inside another hole',        {outer, [2 1; 2 5; 8 5; 8 1; 2 1], [4 2; 4 3; 5 3; 5 2; 4 2]}, 1, 2, 1, 36};

warningState = warning('off','VSkel:holeNotInside'); % keep the test output clean
for ith_case = 1:length(casesToTest(:,1))
    lastwarn('');
    [cleanLoops, loopInfo] = fcn_VSkel_polytopeCleanLoops(casesToTest{ith_case,2});
    [~, warningIdentifier] = lastwarn;
    caseName = casesToTest{ith_case,1};

    % It warns, and says it cleaned up
    assert(strcmp(warningIdentifier,'VSkel:holeNotInside'), 'Case "%s": no warning', caseName);
    assert(loopInfo.FlagCleaned);

    % Pieces, loops and holes
    assert(max(loopInfo.PieceOfLoop)==casesToTest{ith_case,3}, 'Case "%s": wrong number of pieces', caseName);
    assert(numel(cleanLoops)==casesToTest{ith_case,4}, 'Case "%s": wrong number of loops', caseName);
    assert(sum(loopInfo.IsHole)==casesToTest{ith_case,5}, 'Case "%s": wrong number of holes', caseName);

    % Every loop closed; outer loops counter-clockwise, holes clockwise;
    % each piece starts with its outer loop
    totalArea = 0;
    for ith_loop = 1:numel(cleanLoops)
        thisLoop = cleanLoops{ith_loop};
        assert(isequal(thisLoop(1,:), thisLoop(end,:)));
        thisArea = fcn_INTERNAL_signedArea(thisLoop);
        assert((thisArea<0)==loopInfo.IsHole(ith_loop), 'Case "%s": loop %.0f runs the wrong way', caseName, ith_loop);
        totalArea = totalArea + thisArea;
    end
    firstLoopOfEachPiece = [true; diff(loopInfo.PieceOfLoop)~=0];
    assert(~any(loopInfo.IsHole(firstLoopOfEachPiece)));
    assert(abs(totalArea - casesToTest{ith_case,6})<1E-8, 'Case "%s": area %.6f, expected %.6f', caseName, totalArea, casesToTest{ith_case,6});
end
warning(warningState);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Repeated vertices and vertices on a straight wall are removed (Q036 A)
figNum = 20005;
titleString = sprintf('TEST case: Repeated vertices and vertices on a straight wall are removed (Q036 A)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

square = [0 0; 10 0; 10 10; 0 10; 0 0];

% A loop with none of these is not changed
[cleanLoops, loopInfo] = fcn_VSkel_polytopeCleanLoops({square});
assert(isequal(cleanLoops, {square}));
assert(~loopInfo.FlagTidied);

% A repeated vertex (an edge of length 0) is dropped
[cleanLoops, loopInfo] = fcn_VSkel_polytopeCleanLoops({[0 0; 10 0; 10 0; 10 10; 0 10; 0 0]});
assert(isequal(cleanLoops, {square}));
assert(loopInfo.FlagTidied);

% Vertices on a straight wall are removed, also the first vertex of the
% loop, and also in a hole
[cleanLoops, loopInfo] = fcn_VSkel_polytopeCleanLoops({[5 0; 10 0; 10 5; 10 10; 0 10; 0 0; 5 0], [4 4; 4 5; 4 6; 6 6; 6 4; 4 4]});
assert(isequal(cleanLoops, {[10 0; 10 10; 0 10; 0 0; 10 0]; [4 4; 4 6; 6 6; 6 4; 4 4]}));
assert(loopInfo.FlagTidied);

% A vertex where the outline turns back (a thin spike) is kept
spikedLoop = [0 0; 10 0; 10 5; 14 5; 10 5.001; 10 10; 0 10; 0 0];
cleanLoops = fcn_VSkel_polytopeCleanLoops({spikedLoop});
assert(isequal(cleanLoops, {spikedLoop}));

% Three vertices in a line are a line segment
cleanLoops = fcn_VSkel_polytopeCleanLoops({[0 0; 1 0; 2 0; 0 0]});
assert(isequal(cleanLoops, {[0 0; 2 0; 0 0]}));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A single loop given clockwise is turned around, with a warning (Q036 A)
figNum = 20006;
titleString = sprintf('TEST case: A single loop given clockwise is turned around, with a warning (Q036 A)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

clockwiseSquare = [0 0; 0 10; 10 10; 10 0; 0 0];
warningState = warning('off','VSkel:loopClockwise'); % keep the test output clean
lastwarn('');
[cleanLoops, loopInfo] = fcn_VSkel_polytopeCleanLoops(clockwiseSquare);
[~, warningIdentifier] = lastwarn;
warning(warningState);
assert(strcmp(warningIdentifier,'VSkel:loopClockwise'));
assert(isequal(cleanLoops, {flipud(clockwiseSquare)}));
assert(loopInfo.FlagTidied && ~loopInfo.IsHole);

% With several loops, a clockwise loop is a hole, and is not turned
lastwarn('');
[cleanLoops, loopInfo] = fcn_VSkel_polytopeCleanLoops({[-5 -5; 20 -5; 20 20; -5 20; -5 -5], clockwiseSquare});
[~, warningIdentifier] = lastwarn;
assert(~strcmp(warningIdentifier,'VSkel:loopClockwise'));
assert(isequal(cleanLoops{2}, clockwiseSquare));
assert(loopInfo.IsHole(2));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Wrong loops are errors
% (VertexSkeleton W014: the checks no case reached)
figNum = 20007;
titleString = sprintf('TEST case: Wrong loops are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Each bad input, and the text its error message must contain
badCases = {
    {[0 0 0; 1 0 0; 0 1 0; 0 0 0]},   '2 columns';            % three columns
    {[0 0]},                          'at least 2 rows';      % one row
    {[0 0; 1 0; 1 1; 0 1]},           'must be closed'};      % last row is not the first
for ith_case = 1:size(badCases,1)
    flag_errored = false;
    try
        fcn_VSkel_polytopeCleanLoops(badCases{ith_case,1});
    catch ME
        flag_errored = true;
        assert(contains(ME.message, badCases{ith_case,2}));
    end
    assert(flag_errored);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Loops with no area: a point, and a spike that doubles back
% Worked out by hand (VertexSkeleton W014).
% * A loop whose vertices are all at (2,3) is that point: [2 3; 2 3].
% * The unit square with a spike from (1,1) out to (2,1) and back: the
%   % spike's tip has its two neighbours at one place, so it is not taken as
%   % a vertex on a straight wall; the outline then touches itself at (1,1),
%   % and polyshape's clean-up leaves the unit square (area 1), with the
%   % warning VSkel:loopSelfIntersects.
figNum = 20008;
titleString = sprintf('TEST case: Loops with no area: a point, and a spike that doubles back');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[cleanLoops, loopInfo] = fcn_VSkel_polytopeCleanLoops({[2 3; 2 3; 2 3]});
assert(isequal(cleanLoops, {[2 3; 2 3]}));
assert(loopInfo.FlagTidied);

warningState = warning('off','VSkel:loopSelfIntersects'); % keep the test output clean
lastwarn('');
cleanLoops = fcn_VSkel_polytopeCleanLoops({[0 0; 1 0; 1 1; 2 1; 1 1; 0 1; 0 0]});
[~, warningIdentifier] = lastwarn;
warning(warningState);
assert(strcmp(warningIdentifier,'VSkel:loopSelfIntersects'));
assert(isscalar(cleanLoops));
assert(abs(fcn_INTERNAL_signedArea(cleanLoops{1}) - 1)<1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The warnings name many crossings, and several loops touched
% Worked out by hand (VertexSkeleton W014).
% * A five-pointed star drawn in one stroke crosses itself 5 times: the
%   % warning names 3 pairs of edges and "2 more". With a separate square,
%   % the loops' directions decide which are outer loops (both are), and
%   % the square comes through the clean-up as its own piece, of area 1.
% * The 10 x 6 rectangle with two holes that each cross its bottom wall
%   % (2 x 3 holes reaching 2 into it): the outline touches loops 2 and 3,
%   % and becomes one loop with two notches, area 60 - 2*4 = 52.
% * An L-shaped room (area 12) with a small triangular hole (area 0.375)
%   % whose corner touches the room's inward corner (2,2): one loop, area
%   % 11.625.
figNum = 20009;
titleString = sprintf('TEST case: The warnings name many crossings, and several loops touched');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The star and a square
starAngles = (90 + 144*(0:4))'*pi/180;
starLoop = [cos(starAngles) sin(starAngles)];
starLoop = [starLoop; starLoop(1,:)];
warningState = warning('off','VSkel:loopSelfIntersects'); % keep the test output clean
lastwarn('');
[cleanLoops, loopInfo] = fcn_VSkel_polytopeCleanLoops({starLoop, [5 0; 6 0; 6 1; 5 1; 5 0]});
[warningText, warningIdentifier] = lastwarn;
warning(warningState);
assert(strcmp(warningIdentifier,'VSkel:loopSelfIntersects'));
assert(contains(warningText, 'loop 1 (its edges') && contains(warningText, '2 more'));
% (How polyshape splits the star itself is polyshape's own rule; the
% square comes through as a loop of area 1, the only one right of x = 4)
assert(loopInfo.FlagCleaned);
flagIsSquare = cellfun(@(oneLoop) min(oneLoop(:,1))>4, cleanLoops);
assert(1==sum(flagIsSquare));
assert(abs(fcn_INTERNAL_signedArea(cleanLoops{flagIsSquare}) - 1)<1E-10);

% The rectangle with two holes across its bottom wall
warningState = warning('off','VSkel:holeNotInside'); % keep the test output clean
lastwarn('');
cleanLoops = fcn_VSkel_polytopeCleanLoops({[0 0; 10 0; 10 6; 0 6; 0 0], [2 -1; 2 2; 4 2; 4 -1; 2 -1], [6 -1; 6 2; 8 2; 8 -1; 6 -1]});
[warningText, warningIdentifier] = lastwarn;
assert(strcmp(warningIdentifier,'VSkel:holeNotInside'));
assert(contains(warningText, 'loop 1 touches or crosses loop 2 and 3'));
assert(isscalar(cleanLoops));
assert(abs(fcn_INTERNAL_signedArea(cleanLoops{1}) - 52)<1E-10);

% The L-shaped room with a hole touching its inward corner
cleanLoops = fcn_VSkel_polytopeCleanLoops({[0 0; 4 0; 4 2; 2 2; 2 4; 0 4; 0 0], [2 2; 1.5 1; 1 1.5; 2 2]});
warning(warningState);
assert(isscalar(cleanLoops));
assert(abs(fcn_INTERNAL_signedArea(cleanLoops{1}) - 11.625)<1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The plot shows holes in red
figNum = 20010;
titleString = sprintf('TEST case: The plot shows holes in red');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The ring of the design's section 2: the outer loop blue, the hole red
fcn_VSkel_polytopeCleanLoops({[0 0; 10 0; 10 5; 0 5; 0 0], [4 1; 4 4; 6 4; 6 1; 4 1]}, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

assert(isscalar(findobj(figHandle,'Type','line','Color',[1 0 0])));
assert(isscalar(findobj(figHandle,'Type','line','Color',[0 0 1])));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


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

loops = {[0 0; 10 0; 10 5; 0 5; 0 0], [4 1; 4 4; 6 4; 6 1; 4 1]};
[cleanLoops, loopInfo] = fcn_VSkel_polytopeCleanLoops(loops, FigNum=[]);
assert(isequal(cleanLoops, loops(:)));
assert(~loopInfo.FlagCleaned);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Fast mode gives the same results, and still warns and cleans up
loops = {[0 0; 10 0; 10 6; 0 6; 0 0], [4 -1; 4 3; 6 3; 6 -1; 4 -1]};
warningState = warning('off','VSkel:holeNotInside');
[cleanLoopsNormal, loopInfoNormal] = fcn_VSkel_polytopeCleanLoops(loops);
lastwarn('');
[cleanLoopsFast, loopInfoFast] = fcn_VSkel_polytopeCleanLoops(loops, FigNum=-1);
[~, warningIdentifier] = lastwarn;
warning(warningState);
assert(strcmp(warningIdentifier,'VSkel:holeNotInside'));
assert(isequal(cleanLoopsNormal, cleanLoopsFast));
assert(isequal(loopInfoNormal, loopInfoFast));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 20;
loops = {[0 0; 10 0; 10 5; 0 5; 0 0], [4 1; 4 4; 6 4; 6 1; 4 1]};

% Normal mode
tic;
for ith_test = 1:Niterations
    fcn_VSkel_polytopeCleanLoops(loops);
end
slow_method = toc;

% Fast mode, figNum=-1
tic;
for ith_test = 1:Niterations
    fcn_VSkel_polytopeCleanLoops(loops, FigNum=-1);
end
fast_method = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

fprintf(1,'Average time per call (ms): normal %.3f, fast mode %.3f\n', ...
    slow_method*1000/Niterations, fast_method*1000/Niterations);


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

%% BUG case 90001: a loop that crosses itself is repaired, with a warning (B026, Q062 A)
% A simplified outline traced from a picture crossed itself; it got past
% the clean-up and the skeleton stopped deep inside with "NaN or Inf". Now
% the clean-up finds the crossing, warns, and splits the loop with
% polyshape. Here a bow tie (a square whose top corners are swapped) is
% two triangles that meet at one point.
figNum = 90001;
titleString = sprintf('BUG case 90001: a loop that crosses itself is repaired, with a warning (B026, Q062 A)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

bowTie = [0 0; 10 0; 0 10; 10 10; 0 0];
warningState = warning('off','VSkel:loopSelfIntersects'); % keep the test output clean
lastwarn('');
[cleanLoops, loopInfo] = fcn_VSkel_polytopeCleanLoops(bowTie);
[warningText, warningIdentifier] = lastwarn;
warning(warningState);
assert(strcmp(warningIdentifier,'VSkel:loopSelfIntersects'));
assert(contains(warningText,'loop 1'));
assert(loopInfo.FlagCleaned);
% Two triangles (as separate loops, or as one loop pinched at the point
% where they meet), counter-clockwise, together the bow tie's area (50)
loopAreas = cellfun(@(oneLoop) fcn_INTERNAL_signedArea(oneLoop), cleanLoops);
assert(all(loopAreas > 0));
assert(abs(sum(loopAreas) - 50) < 1E-9);

% The thin spike of TEST case 20005 (1 mm wide) does not count as touching
% itself: it is kept, with no warning
spikedLoop = [0 0; 10 0; 10 5; 14 5; 10 5.001; 10 10; 0 10; 0 0];
lastwarn('');
cleanLoops = fcn_VSkel_polytopeCleanLoops({spikedLoop});
[~, warningIdentifier] = lastwarn;
assert(~strcmp(warningIdentifier,'VSkel:loopSelfIntersects'));
assert(isequal(cleanLoops, {spikedLoop}));

% The skeleton runs on a shape that crosses itself (it stopped before)
warningState = warning('off','VSkel:loopSelfIntersects');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(bowTie, FigNum=-1);
warning(warningState);
assert(numel(cut_distance) >= 2 && ~isempty(vertexSkeleton));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Fail conditions
if 1==0

    %% FAIL case: a counter-clockwise loop inside an outer loop (Q023 A;
    % checked by TEST case 20003)
    loops = {[0 0; 10 0; 10 5; 0 5; 0 0], [2 2; 8 2; 8 3; 2 3; 2 2]};
    fcn_VSkel_polytopeCleanLoops(loops);

    %% Not a fail case any more: a loop that crosses itself is repaired
    % with a warning (BUG case 90001)

    %% FAIL case: a loop that is not closed
    loops = {[0 0; 10 0; 10 5; 0 5]};
    fcn_VSkel_polytopeCleanLoops(loops);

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

%% fcn_INTERNAL_signedArea
function signedArea = fcn_INTERNAL_signedArea(closedLoop)
% The signed area of a closed loop: positive if counter-clockwise
signedArea = 0.5*sum(closedLoop(1:end-1,1).*closedLoop(2:end,2) - closedLoop(2:end,1).*closedLoop(1:end-1,2));
end % Ends fcn_INTERNAL_signedArea
