% script_test_fcn_VSkel_polytopeFindMaxEdgeCut.m
% tests fcn_VSkel_polytopeFindMaxEdgeCut.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2025_05_04 by Sean Brennan
% - first written by S. Brennan
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - moved to test script template v1.2 (VertexSkeleton W003, D019): DEMO,
%   % TEST, FAST, BUG and fail sections; 5-digit figure numbers; plots
%   % checked in the case's own figure, not gcf
%   % * Old case 0001 is DEMO 10001
%   % * The basic cases 1001 to 1006 are TEST 20001 to 20006; the
%   %   % enclosing-polytopes case 2001 is TEST 20007
%   % * The fast mode cases 9901, 9902, 9903 are FAST 80001 to 80003
%   % * Nothing dropped. The checks "length(max_edge_cuts(1,:)) == 1" are
%   %   % written as isscalar(max_edge_cuts(1,:)), the same check, as the
%   %   % Code Analyzer asks
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the function takes Name=Value options (VertexSkeleton W006, D020): the
%   % DEMO call and FAST cases 80001, 80002 use FigNum=...; new TEST cases
%   % 20008 (old and new forms give the same results) and 20009 (the
%   % figure number given both ways is an error)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST case 20010 for an error line no test ran (coverage,
%   % VertexSkeleton W014): 3D vertices are an error
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST case 20011: the function, now solved for all edges at once,
%   % gives the same cuts as the PathClass call it replaced, on every test
%   % shape (VertexSkeleton W033)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - 2D only (VertexSkeleton W043, D060): no case passed 3D input and
%   % expected it to work, so none is removed (nothing to keep in
%   % Archive3D/Functions/); case 20010 now expects the identifier
%   % VSkel:badInput (input check) and, in fast mode, VSkel:only2D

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
% Checks that need captured output (evalc) or hidden setup go in the TEST
% cases below, never here.

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: Random 2D polytope
figNum = 10001;
titleString = sprintf('DEMO case: Random 2D polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% This polytope has two nonconvex vertices facing each other. Its corners
% are in order, one row per corner, columns x and y, with the first corner
% repeated at the end to close it
vertices = [5 4; 6 0; 10 0; 10 7; 8 8; 10 9; 10 10; 0 10; 0 0; 4 0; 5 4];

% The edge normals and the directions each vertex moves, needed as inputs
[unit_normal_vectors, unit_vertex_projection_vectors, ~, ~] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);

% The call, exactly as you would type it:
%   vertices                       - the corners of the polytope, above
%   unit_normal_vectors            - inward unit vector of each edge
%   unit_vertex_projection_vectors - unit direction each vertex moves
%   FigNum=figNum                  - the figure to plot into (omit it for
%                                    no plot)
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(length(max_edge_cuts(:,1)) == length(vertices(:,1)));
assert(isscalar(max_edge_cuts(1,:)));

% Check that all values make sense
assert(all(max_edge_cuts>=0));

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

% Single polytopes: 20001 to 20006

%% TEST case: Non-normal wall shrinking
figNum = 20001;
titleString = sprintf('TEST case: Non-normal wall shrinking');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% this polytope has a vertical wall
vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
[unit_normal_vectors, unit_vertex_projection_vectors, ~, ~] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);

max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(length(max_edge_cuts(:,1)) == length(vertices(:,1)));
assert(isscalar(max_edge_cuts(1,:)));

% Check that all values make sense
assert(all(max_edge_cuts>=0));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Square
figNum = 20002;
titleString = sprintf('TEST case: Square');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 1 0; 1 1; 0 1; 0 0]*10;
[unit_normal_vectors, unit_vertex_projection_vectors, ~, ~] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);

max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(length(max_edge_cuts(:,1)) == length(vertices(:,1)));
assert(isscalar(max_edge_cuts(1,:)));

% Check that all values make sense
assert(all(max_edge_cuts>=0));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Wide rectangle
figNum = 20003;
titleString = sprintf('TEST case: Wide rectangle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 1 0; 1 0.5; 0 0.5; 0 0]*10;
[unit_normal_vectors, unit_vertex_projection_vectors, ~, ~] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);

max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(length(max_edge_cuts(:,1)) == length(vertices(:,1)));
assert(isscalar(max_edge_cuts(1,:)));

% Check that all values make sense
assert(all(max_edge_cuts>=0));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Tall rectangle
figNum = 20004;
titleString = sprintf('TEST case: Tall rectangle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 0.5 0; 0.5 1; 0 1; 0 0]*10;
[unit_normal_vectors, unit_vertex_projection_vectors, ~, ~] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);

max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(length(max_edge_cuts(:,1)) == length(vertices(:,1)));
assert(isscalar(max_edge_cuts(1,:)));

% Check that all values make sense
assert(all(max_edge_cuts>=0));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Goofy polytope
figNum = 20005;
titleString = sprintf('TEST case: Goofy polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 10 0; 5 15; 4 17; 1 13; 0 5; 0 0];
[unit_normal_vectors, unit_vertex_projection_vectors, ~, ~] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);

max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(length(max_edge_cuts(:,1)) == length(vertices(:,1)));
assert(isscalar(max_edge_cuts(1,:)));

% Check that all values make sense
assert(all(max_edge_cuts>=0));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Non-convex 2D polytope
figNum = 20006;
titleString = sprintf('TEST case: Non-convex 2D polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% this polytope has a vertical wall
vertices = [0 0; 3/5 0; 1 1; 7/5 0; 2 0; 1 2; 0 1; 0 0]*5;
[unit_normal_vectors, unit_vertex_projection_vectors, ~, ~] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);

max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(length(max_edge_cuts(:,1)) == length(vertices(:,1)));
assert(isscalar(max_edge_cuts(1,:)));

% Check that all values make sense
assert(all(max_edge_cuts>=0));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


% Enclosing 2D polytopes: 20007

%% TEST case: A rectangle inside a rectangle
figNum = 20007;
titleString = sprintf('TEST case: A rectangle inside a rectangle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% this polytope is a rectangle embedded within a rectangle
clear vertices
vertices{1} = [0 0; 10 0; 10 5; 0 5; 0 0];
vertices{2} = flipud([4 1; 6 1; 6 4; 4 4; 4 1]);

[unit_normal_vectors, unit_vertex_projection_vectors, ~, ~] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);

max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(iscell(max_edge_cuts));

for ith_poly = 1:length(vertices)

    % Check variable sizes
    assert(length(max_edge_cuts{ith_poly}(:,1)) == length(vertices{ith_poly}(:,1)));
    assert(isscalar(max_edge_cuts{ith_poly}(1,:)));

    % Check that all values make sense
    assert(all(max_edge_cuts{ith_poly}>=0));

end

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


% Both forms of the call: 20008 to 20009

%% TEST case: Old positional and new Name=Value calls give the same results
figNum = 20008;
titleString = sprintf('TEST case: Old positional and new Name=Value calls give the same results');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% One polytope, and a cell array of two polytopes
vertices = [5 4; 6 0; 10 0; 10 7; 8 8; 10 9; 10 10; 0 10; 0 0; 4 0; 5 4];
[unit_normal_vectors, unit_vertex_projection_vectors, ~, ~] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
cellVertices = {[0 0; 10 0; 10 5; 0 5; 0 0], flipud([4 1; 6 1; 6 4; 4 4; 4 1])};
[cellNormals, cellProjections, ~, ~] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(cellVertices,-1);

% No optional input, fast mode, empty figure number, and a plot
oldNone  = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors);
oldFast  = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, -1);
newFast  = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, FigNum=-1);
oldEmpty = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, []);
newEmpty = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, FigNum=[]);
oldPlot  = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, figNum);
newPlot  = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, FigNum=figNum);
oldCell  = fcn_VSkel_polytopeFindMaxEdgeCut(cellVertices, cellNormals, cellProjections, -1);
newCell  = fcn_VSkel_polytopeFindMaxEdgeCut(cellVertices, cellNormals, cellProjections, FigNum=-1);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Every output is the same both ways
assert(isequal(oldFast, newFast));
assert(isequal(oldEmpty, newEmpty));
assert(isequal(oldPlot, newPlot));
assert(isequal(oldNone, newFast));
assert(isequal(oldCell, newCell));
assert(iscell(newCell));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: An input given both ways is an error
figNum = 20009;
titleString = sprintf('TEST case: An input given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vertices = [0 0; 1 0; 1 1; 0 1; 0 0]*10;
[unit_normal_vectors, unit_vertex_projection_vectors, ~, ~] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);

% The figure number given as fig_num and as FigNum at once
flagErrored = false;
try
    fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, -1, FigNum=-1);
catch
    flagErrored = true;
end
assert(flagErrored);

% Make sure no plot opened up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: 3D vertices are an error
% Only 2D is written: the input checks refuse 3 columns (VSkel:badInput),
% and in fast mode, where the checks are skipped, the function itself does
% (VSkel:only2D)
figNum = 20010;
titleString = sprintf('TEST case: 3D vertices are an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A closed triangle in 3D (four rows, the first repeated), with vectors of
% the right sizes (their values do not matter here)
vertices3D = [0 0 0; 1 0 0; 0 1 0; 0 0 0];
vectors3D = zeros(4,3);
flagErrored = false;
try
    fcn_VSkel_polytopeFindMaxEdgeCut(vertices3D, vectors3D, vectors3D, FigNum=[]);
catch ME
    flagErrored = true;
    assert(any(strcmp(ME.identifier, {'VSkel:badInput','VSkel:only2D'}))); % the input check, or the function if checks are off
end
assert(flagErrored);

% Fast mode: no input checks, so the function's own refusal is reached
flagErrored = false;
try
    fcn_VSkel_polytopeFindMaxEdgeCut(vertices3D, vectors3D, vectors3D, FigNum=-1);
catch ME
    flagErrored = true;
    assert(strcmp(ME.identifier, 'VSkel:only2D'));
end
assert(flagErrored);

% Make sure no plot opened up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The same cuts as the PathClass call it replaced, on every test shape
% (VertexSkeleton W033.) The function finds, for all edges at once, where
% the rays from each edge's two vertices cross. It used to call
% fcn_Path_findProjectionHitOntoPath (PathClass) once per edge; the helper
% below still does, and the two must agree on the outer loop of every test
% shape. Skipped, with a note, if PathClass is not on the path.
figNum = 20011;
titleString = sprintf('TEST case: The same cuts as the PathClass call it replaced, on every test shape');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

if exist('fcn_Path_findProjectionHitOntoPath','file')~=2
    fprintf(1,'   Skipped: PathClass (fcn_Path_findProjectionHitOntoPath) is not on the path.\n');
else
    [shapeNames, shapeInfo] = fcn_VSkel_loadTestShape('list');
    Ncompared = 0;
    for ith_shape = 1:numel(shapeNames)
        if shapeInfo(ith_shape).IsCleanupCase
            continue
        end
        loops = fcn_VSkel_loadTestShape(shapeNames{ith_shape});
        outerLoop = loops{1};
        if size(outerLoop,1)<=4
            continue % a triangle or less: no edge cut is used
        end
        [unitNormals, unitProjections] = fcn_VSkel_polytopeFindUnitDirectionVectors(outerLoop, -1);
        newCuts = fcn_VSkel_polytopeFindMaxEdgeCut(outerLoop, unitNormals, unitProjections, FigNum=-1);
        oldCuts = fcn_INTERNAL_maxEdgeCutsByPathClass(outerLoop, unitNormals, unitProjections);
        assert(isequal(isinf(newCuts), isinf(oldCuts)), 'Shape ''%s'': different edges have a cut', shapeNames{ith_shape});
        finiteCuts = ~isinf(newCuts);
        assert(max([0; abs(newCuts(finiteCuts) - oldCuts(finiteCuts))]) <= 1E-9*max([1; abs(oldCuts(finiteCuts))]), 'Shape ''%s'': the cuts differ', shapeNames{ith_shape});
        Ncompared = Ncompared + 1;
    end
    fprintf(1,'   %.0f shapes compared\n', Ncompared);
    assert(Ncompared>=30);
end

% Make sure no plot opened up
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

vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
[unit_normal_vectors, unit_vertex_projection_vectors, ~, ~] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);

max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, FigNum=[]);

% Check variable types
assert(length(max_edge_cuts(:,1)) == length(vertices(:,1)));
assert(isscalar(max_edge_cuts(1,:)));

% Check that all values make sense
assert(all(max_edge_cuts>=0));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
[unit_normal_vectors, unit_vertex_projection_vectors, ~, ~] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);

max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, FigNum=-1);

% Check variable types
assert(length(max_edge_cuts(:,1)) == length(vertices(:,1)));
assert(isscalar(max_edge_cuts(1,:)));

% Check that all values make sense
assert(all(max_edge_cuts>=0));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 100;

% Set up polytopes
load('testData_fcn_VSkel_plotPolytopes.mat','polytopes','polytopes2');

vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
[unit_normal_vectors, unit_vertex_projection_vectors, ~, ~] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);

% Normal mode
tic;
for ith_test = 1:Niterations
    max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, ([]));
end
slow_method = toc;

% Fast mode, figNum=-1
tic;
for ith_test = 1:Niterations
    max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));
end
fast_method = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% Plot results as bar chart
figure(373737);
clf;
X = categorical({'Normal mode','Fast mode'});
X = reordercats(X,{'Normal mode','Fast mode'}); % Forces bars to appear in this exact order, not alphabetized
Y = [slow_method fast_method ]*1000/Niterations;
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

    % (none yet)

end


%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% fcn_INTERNAL_maxEdgeCutsByPathClass
function maxEdgeCuts = fcn_INTERNAL_maxEdgeCutsByPathClass(vertices, unitNormals, unitProjections)
% The max edge cuts as fcn_VSkel_polytopeFindMaxEdgeCut found them before
% VertexSkeleton W033: one PathClass call per edge, for the crossing of the
% ray from the edge's start vertex with the ray from its end vertex (both
% of length twice the shape's size). Used only to check the new code.
NumUniqueVerticies = size(vertices,1)-1;
maxEdgeCuts = inf(NumUniqueVerticies+1,1);
edgeStartVectors = unitProjections(1:NumUniqueVerticies,:);
edgeEndVectors   = unitProjections(2:NumUniqueVerticies+1,:);
sizePlot = 2*(max(max(vertices)) - min(min(vertices)));
crossValues = edgeStartVectors(:,1).*edgeEndVectors(:,2) - edgeStartVectors(:,2).*edgeEndVectors(:,1);
for thisEdgeID = find(crossValues>0)'
    vertexStart = vertices(thisEdgeID,:);
    vertexEnd   = vertices(thisEdgeID+1,:);
    path = [vertexStart; vertexStart + sizePlot*edgeStartVectors(thisEdgeID,:)];
    [distance, location] = fcn_Path_findProjectionHitOntoPath(path, ...
        vertexEnd, vertexEnd + sizePlot*edgeEndVectors(thisEdgeID,:), (0), ([]));
    if ~isnan(distance)
        maxEdgeCuts(thisEdgeID) = sum(unitNormals(thisEdgeID,:).*(location - vertexStart),2);
    end
end
end % Ends fcn_INTERNAL_maxEdgeCutsByPathClass
