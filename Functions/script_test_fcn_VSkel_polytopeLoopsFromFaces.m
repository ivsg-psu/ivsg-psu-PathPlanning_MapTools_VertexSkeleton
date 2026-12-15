% script_test_fcn_VSkel_polytopeLoopsFromFaces.m
% tests fcn_VSkel_polytopeLoopsFromFaces.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the code (VertexSkeleton W010, Q025 A, D016)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST case 20008 for an error line no test ran (coverage,
%   % VertexSkeleton W014): vertices that are not xy points are an error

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

%% DEMO case: The loops of a rectangle with a hole
figNum = 10001;
titleString = sprintf('DEMO case: The loops of a rectangle with a hole');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The shape as vertices and faces: a 10 x 5 rectangle with a hole from 4
% to 6 in x and 1 to 4 in y. Each row of Faces is one edge, [start end],
% with the inside on its left.
Vertices = [0 0; 10 0; 10 5; 0 5; 4 1; 4 4; 6 4; 6 1];
Faces    = [1 2; 2 3; 3 4; 4 1; 5 6; 6 7; 7 8; 8 5];

% The call, exactly as you would type it:
%   Vertices - one row per vertex, defined above
%   Faces    - one row per edge, defined above
%   FigNum   - the figure to plot into (leave it out for no plot)
loops = fcn_VSkel_polytopeLoopsFromFaces(Vertices, Faces, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types and sizes
assert(iscell(loops));
assert(isequal(size(loops),[1 2]));

% Check variable values: the outer loop and the hole, each closed
assert(isequal(loops{1},[0 0; 10 0; 10 5; 0 5; 0 0]));
assert(isequal(loops{2},[4 1; 4 4; 6 4; 6 1; 4 1]));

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

%% TEST case: A point and a line segment
figNum = 20001;
titleString = sprintf('TEST case: A point and a line segment');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A point: one vertex, no edge
loops = fcn_VSkel_polytopeLoopsFromFaces([3 4], zeros(0,2));
assert(isequal(loops,{[3 4; 3 4]}));

% A line segment: two vertices, the edges there and back
loops = fcn_VSkel_polytopeLoopsFromFaces([0 0; 2 1], [1 2; 2 1]);
assert(isequal(loops,{[0 0; 2 1; 0 0]}));

% Nothing at all
loops = fcn_VSkel_polytopeLoopsFromFaces(zeros(0,2), zeros(0,2));
assert(iscell(loops) && isempty(loops));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Edges given in any order give the same loop
figNum = 20002;
titleString = sprintf('TEST case: Edges given in any order give the same loop');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The square's edges, shuffled: the loop still starts at vertex 1 and
% follows the edges' directions
Vertices = [0 0; 1 0; 1 1; 0 1];
loops = fcn_VSkel_polytopeLoopsFromFaces(Vertices, [3 4; 1 2; 4 1; 2 3]);
assert(isequal(loops,{[0 0; 1 0; 1 1; 0 1; 0 0]}));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A vertex in no edge is a point, in vertex order
figNum = 20003;
titleString = sprintf('TEST case: A vertex in no edge is a point, in vertex order');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A segment (vertices 1, 2), a point (3), then a triangle (4 to 6)
Vertices = [0 0; 2 0; 5 5; 10 0; 12 0; 11 1];
Faces = [1 2; 2 1; 4 5; 5 6; 6 4];
loops = fcn_VSkel_polytopeLoopsFromFaces(Vertices, Faces);
assert(isequal(loops,{[0 0; 2 0; 0 0], [5 5; 5 5], [10 0; 12 0; 11 1; 10 0]}));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A shared vertex is followed loop by loop
figNum = 20004;
titleString = sprintf('TEST case: A shared vertex is followed loop by loop');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Two triangles that use the same vertex number 1 (a hand-made input; the
% vertex skeleton never shares a vertex between loops). Each edge is used
% once, so two loops come out, both starting at vertex 1.
Vertices = [1 1; 0 0; 1 0; 2 1; 2 2];
Faces = [1 2; 2 3; 3 1; 1 4; 4 5; 5 1];
loops = fcn_VSkel_polytopeLoopsFromFaces(Vertices, Faces);
assert(numel(loops)==2);
assert(isequal(loops{1},[1 1; 0 0; 1 0; 1 1]));
assert(isequal(loops{2},[1 1; 2 1; 2 2; 1 1]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Edges that do not close into loops are an error
figNum = 20005;
titleString = sprintf('TEST case: Edges that do not close into loops are an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

flag_errored = false;
try
    fcn_VSkel_polytopeLoopsFromFaces([0 0; 1 0; 1 1], [1 2; 2 3]);
catch ME
    flag_errored = true;
    assert(contains(ME.message,'do not close into loops'));
end
assert(flag_errored);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A vertex number past the end of Vertices is an error
figNum = 20006;
titleString = sprintf('TEST case: A vertex number past the end of Vertices is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

flag_errored = false;
try
    fcn_VSkel_polytopeLoopsFromFaces([0 0; 1 0; 1 1], [1 2; 2 3; 3 4]);
catch ME
    flag_errored = true;
    assert(contains(ME.message,'vertex number from 1 to 3'));
end
assert(flag_errored);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The round trip from a vertex skeleton
figNum = 20007;
titleString = sprintf('TEST case: The round trip from a vertex skeleton');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Each piece of a real skeleton chains into one closed loop whose vertices
% are the piece's vertices, in order (a dumbbell: it splits, then each
% part shrinks to a point)
vertices = [0 0; 4 0; 4 1.5; 8 1.5; 8 0; 12 0; 12 4; 8 4; 8 2.5; 4 2.5; 4 4; 0 4; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);
for ith_depth = 1:length(cut_distance)
    for ith_piece = 1:length(vertexSkeleton(ith_depth).polytope)
        piece = vertexSkeleton(ith_depth).polytope(ith_piece);
        loops = fcn_VSkel_polytopeLoopsFromFaces(piece.Vertices, piece.Faces);
        assert(isscalar(loops));
        assert(isequal(loops{1},[piece.Vertices; piece.Vertices(1,:)]));
    end
end
% The first depth is the shape given
firstPiece = vertexSkeleton(1).polytope(1);
assert(isequal(fcn_VSkel_polytopeLoopsFromFaces(firstPiece.Vertices, firstPiece.Faces),{vertices}));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Vertices that are not xy points are an error
% (VertexSkeleton W014: the check no case reached)
figNum = 20008;
titleString = sprintf('TEST case: Vertices that are not xy points are an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Three columns, and text
badVertices = {[0 0 0; 1 0 0; 0 1 0], 'abc'};
for ith_case = 1:numel(badVertices)
    flag_errored = false;
    try
        fcn_VSkel_polytopeLoopsFromFaces(badVertices{ith_case}, [1 2; 2 3; 3 1]);
    catch ME
        flag_errored = true;
        assert(contains(ME.message,'Vertices must be a matrix of xy points'));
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

loops = fcn_VSkel_polytopeLoopsFromFaces([0 0; 10 0; 10 5; 0 5; 4 1; 4 4; 6 4; 6 1], ...
    [1 2; 2 3; 3 4; 4 1; 5 6; 6 7; 7 8; 8 5], FigNum=[]);
assert(isequal(loops,{[0 0; 10 0; 10 5; 0 5; 0 0], [4 1; 4 4; 6 4; 6 1; 4 1]}));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

loops = fcn_VSkel_polytopeLoopsFromFaces([0 0; 10 0; 10 5; 0 5; 4 1; 4 4; 6 4; 6 1], ...
    [1 2; 2 3; 3 4; 4 1; 5 6; 6 7; 7 8; 8 5], FigNum=-1);
assert(isequal(loops,{[0 0; 10 0; 10 5; 0 5; 0 0], [4 1; 4 4; 6 4; 6 1; 4 1]}));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 200;
Vertices = [0 0; 10 0; 10 5; 0 5; 4 1; 4 4; 6 4; 6 1];
Faces = [1 2; 2 3; 3 4; 4 1; 5 6; 6 7; 7 8; 8 5];

tic;
for ith_test = 1:Niterations
    loops = fcn_VSkel_polytopeLoopsFromFaces(Vertices, Faces, FigNum=[]);
end
slow_method = toc;

tic;
for ith_test = 1:Niterations
    loops = fcn_VSkel_polytopeLoopsFromFaces(Vertices, Faces, FigNum=-1);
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

    %% Fails because the edges do not close (no edge leaves vertex 3)
    fcn_VSkel_polytopeLoopsFromFaces([0 0; 1 0; 1 1], [1 2; 2 3]);

    %% Fails because Faces names a vertex that does not exist
    fcn_VSkel_polytopeLoopsFromFaces([0 0; 1 0; 1 1], [1 2; 2 3; 3 4]);

    %% Fails because Vertices has 3 columns
    fcn_VSkel_polytopeLoopsFromFaces([0 0 0; 1 0 0], [1 2; 2 1]);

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
