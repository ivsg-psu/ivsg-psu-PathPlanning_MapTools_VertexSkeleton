% script_test_fcn_VSkel_polytopeFacesFromLoops.m
% tests fcn_VSkel_polytopeFacesFromLoops.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the code (VertexSkeleton W010, Q025 A, D016)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST case 20009 for an error line no test ran (coverage,
%   % VertexSkeleton W014): a loop of the wrong shape is an error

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

%% DEMO case: A rectangle with a hole, as vertices and faces
figNum = 10001;
titleString = sprintf('DEMO case: A rectangle with a hole, as vertices and faces');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The shape: a 10 x 5 rectangle (counter-clockwise) with a hole from 4 to
% 6 in x and 1 to 4 in y (clockwise). Each loop repeats its first corner
% at the end.
outerLoop = [0 0; 10 0; 10 5; 0 5; 0 0];
holeLoop  = [4 1; 4 4; 6 4; 6 1; 4 1];

% The call, exactly as you would type it:
%   {outerLoop, holeLoop} - the loops, in a cell array
%   FigNum                - the figure to plot into (leave it out for no plot)
[Vertices, Faces] = fcn_VSkel_polytopeFacesFromLoops({outerLoop, holeLoop}, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types and sizes
assert(isnumeric(Vertices));
assert(isnumeric(Faces));
assert(isequal(size(Vertices),[8 2]));
assert(isequal(size(Faces),[8 2]));

% Check variable values: the example in the design (section 6.3)
assert(isequal(Vertices,[0 0; 10 0; 10 5; 0 5; 4 1; 4 4; 6 4; 6 1]));
assert(isequal(Faces,[1 2; 2 3; 3 4; 4 1; 5 6; 6 7; 7 8; 8 5]));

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

%% TEST case: One loop given as a matrix
figNum = 20001;
titleString = sprintf('TEST case: One loop given as a matrix');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[Vertices, Faces] = fcn_VSkel_polytopeFacesFromLoops([0 0; 1 0; 1 1; 0 1; 0 0]);
assert(isequal(Vertices,[0 0; 1 0; 1 1; 0 1]));
assert(isequal(Faces,[1 2; 2 3; 3 4; 4 1]));

% The same loop in a 1x1 cell array gives the same answer
[Vertices2, Faces2] = fcn_VSkel_polytopeFacesFromLoops({[0 0; 1 0; 1 1; 0 1; 0 0]});
assert(isequal(Vertices2,Vertices));
assert(isequal(Faces2,Faces));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A single point has one vertex and no edge
figNum = 20002;
titleString = sprintf('TEST case: A single point has one vertex and no edge');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[Vertices, Faces] = fcn_VSkel_polytopeFacesFromLoops([3 4; 3 4]);
assert(isequal(Vertices,[3 4]));
assert(isequal(size(Faces),[0 2]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A line segment has two vertices and two edges
figNum = 20003;
titleString = sprintf('TEST case: A line segment has two vertices and two edges');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[Vertices, Faces] = fcn_VSkel_polytopeFacesFromLoops([0 0; 2 1; 0 0]);
assert(isequal(Vertices,[0 0; 2 1]));
assert(isequal(Faces,[1 2; 2 1]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Vertex numbers go on from one loop to the next
figNum = 20004;
titleString = sprintf('TEST case: Vertex numbers go on from one loop to the next');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A segment, then a point, then a triangle
loops = {[0 0; 2 0; 0 0], [5 5; 5 5], [10 0; 12 0; 11 1; 10 0]};
[Vertices, Faces] = fcn_VSkel_polytopeFacesFromLoops(loops);
assert(isequal(Vertices,[0 0; 2 0; 5 5; 10 0; 12 0; 11 1]));
assert(isequal(Faces,[1 2; 2 1; 4 5; 5 6; 6 4]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Two vertices at one place are never merged
figNum = 20005;
titleString = sprintf('TEST case: Two vertices at one place are never merged');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Two triangles touching at the point (1,1), and a loop with a repeated
% vertex (an edge of length 0): every vertex keeps its own row
loops = {[0 0; 1 0; 1 1; 0 0], [1 1; 2 1; 2 2; 1 1], [0 5; 1 5; 1 5; 0 6; 0 5]};
[Vertices, Faces] = fcn_VSkel_polytopeFacesFromLoops(loops);
assert(size(Vertices,1)==3+3+4);
assert(isequal(Vertices(3,:),Vertices(4,:)));   % the shared point, twice
assert(isequal(Vertices(8,:),Vertices(9,:)));   % the repeated vertex, twice
assert(isequal(Faces,[1 2; 2 3; 3 1; 4 5; 5 6; 6 4; 7 8; 8 9; 9 10; 10 7]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The round trip, loops to faces to loops, gives the same loops
figNum = 20006;
titleString = sprintf('TEST case: The round trip, loops to faces to loops, gives the same loops');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Several sets of loops, each with the same start vertex and order after
% the round trip
allLoopSets = {
    {[0 0; 10 0; 10 5; 0 5; 0 0], [4 1; 4 4; 6 4; 6 1; 4 1]}   % the ring
    {[0 0; 2 0; 0 0], [5 5; 5 5], [10 0; 12 0; 11 1; 10 0]}     % segment, point, triangle
    {[0 0; 1 0; 1 1; 0 0], [1 1; 2 1; 2 2; 1 1]}               % touching at a point
    {[0 5; 1 5; 1 5; 0 6; 0 5]}                                % a repeated vertex
    {[1 1; 1 1]}                                               % a single point
    {}                                                         % nothing
    };
for ith_set = 1:numel(allLoopSets)
    loopsIn = allLoopSets{ith_set};
    [Vertices, Faces] = fcn_VSkel_polytopeFacesFromLoops(loopsIn);
    loopsOut = fcn_VSkel_polytopeLoopsFromFaces(Vertices, Faces);
    assert(numel(loopsOut)==numel(loopsIn));
    for ith_loop = 1:numel(loopsIn)
        assert(isequal(loopsOut{ith_loop},loopsIn{ith_loop}));
    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The inside is on the left of each edge
figNum = 20007;
titleString = sprintf('TEST case: The inside is on the left of each edge');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% With the inside on the left of every edge, the area worked out edge by
% edge (half the sum of x_start*y_end - x_end*y_start) is the area of the
% shape: for the ring, 10*5 - 2*3 = 44. No chaining into loops is needed.
[Vertices, Faces] = fcn_VSkel_polytopeFacesFromLoops({[0 0; 10 0; 10 5; 0 5; 0 0], [4 1; 4 4; 6 4; 6 1; 4 1]});
edgeStarts = Vertices(Faces(:,1),:);
edgeEnds   = Vertices(Faces(:,2),:);
signedArea = 0.5*sum(edgeStarts(:,1).*edgeEnds(:,2) - edgeEnds(:,1).*edgeStarts(:,2));
assert(abs(signedArea-44)<1E-12);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A loop that is not closed is an error
figNum = 20008;
titleString = sprintf('TEST case: A loop that is not closed is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

flag_errored = false;
try
    fcn_VSkel_polytopeFacesFromLoops({[0 0; 1 0; 1 1; 0 0], [5 5; 6 5; 6 6]});
catch ME
    flag_errored = true;
    assert(contains(ME.message,'Loop 2 is not closed'));
end
assert(flag_errored);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A loop of the wrong shape is an error
% (VertexSkeleton W014: the check no case reached)
figNum = 20009;
titleString = sprintf('TEST case: A loop of the wrong shape is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Three columns, one row, and text: each is an error naming the loop
badLoops = {[0 0 0; 1 0 0; 0 1 0; 0 0 0], [0 0], 'square'};
for ith_case = 1:numel(badLoops)
    flag_errored = false;
    try
        fcn_VSkel_polytopeFacesFromLoops({[0 0; 1 0; 1 1; 0 0], badLoops{ith_case}});
    catch ME
        flag_errored = true;
        assert(contains(ME.message,'Loop 2 must be a matrix of xy points'));
    end
    assert(flag_errored);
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

[Vertices, Faces] = fcn_VSkel_polytopeFacesFromLoops({[0 0; 10 0; 10 5; 0 5; 0 0], [4 1; 4 4; 6 4; 6 1; 4 1]}, FigNum=[]);
assert(isequal(Vertices,[0 0; 10 0; 10 5; 0 5; 4 1; 4 4; 6 4; 6 1]));
assert(isequal(Faces,[1 2; 2 3; 3 4; 4 1; 5 6; 6 7; 7 8; 8 5]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

[Vertices, Faces] = fcn_VSkel_polytopeFacesFromLoops({[0 0; 10 0; 10 5; 0 5; 0 0], [4 1; 4 4; 6 4; 6 1; 4 1]}, FigNum=-1);
assert(isequal(Vertices,[0 0; 10 0; 10 5; 0 5; 4 1; 4 4; 6 4; 6 1]));
assert(isequal(Faces,[1 2; 2 3; 3 4; 4 1; 5 6; 6 7; 7 8; 8 5]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 200;
loops = {[0 0; 10 0; 10 5; 0 5; 0 0], [4 1; 4 4; 6 4; 6 1; 4 1]};

tic;
for ith_test = 1:Niterations
    [Vertices, Faces] = fcn_VSkel_polytopeFacesFromLoops(loops, FigNum=[]);
end
slow_method = toc;

tic;
for ith_test = 1:Niterations
    [Vertices, Faces] = fcn_VSkel_polytopeFacesFromLoops(loops, FigNum=-1);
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

    %% Fails because the loop is not closed (last row is not the first)
    fcn_VSkel_polytopeFacesFromLoops([0 0; 1 0; 1 1]);

    %% Fails because the loop has 3 columns
    fcn_VSkel_polytopeFacesFromLoops([0 0 0; 1 0 0; 0 0 0]);

    %% Fails because the option name is misspelled
    fcn_VSkel_polytopeFacesFromLoops([0 0; 1 0; 0 0], FigNumber=1);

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
