% script_test_fcn_VSkel_polytopeFindVertexSkeleton_2DConvex.m
% tests fcn_VSkel_polytopeFindVertexSkeleton_2DConvex.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2022_02_15 by Sean Brennan
% - first written by S. Brennan
%
% 2025_04_29 by Sean Brennan
% - updated main script for VSkel library implementation
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - moved to test script template v1.2 (VertexSkeleton W003, D019): DEMO,
%   % TEST, FAST, BUG and fail sections; 5-digit figure numbers; plots
%   % checked in the case's own figure, not gcf
%   % * The "Demonstration Examples" case (old figure 9001) is DEMO 10001,
%   %   % with its "if 1==0" plot of nested cuts kept, still switched off.
%   %   % The six plotting "Basic testing examples" (1001-1006) are TEST
%   %   % 20001-20006; the random-polytope case keeps its second figure
%   %   % (old 1106), now 20106. The two no-figure cases (1007, 1008) are
%   %   % FAST 80001 (empty fig_num) and 80002 (fig_num=-1).
%   % * No BUG cases or fail conditions yet; nothing dropped
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the function takes Name=Value options (VertexSkeleton W006, D020): the
%   % DEMO case and FAST cases 80001 and 80002 use FigNum=...; new TEST
%   % cases 20007 (the old positional and new Name=Value calls give the
%   % same results) and 20008 (giving the figure number both ways is an
%   % error)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST cases for lines no test ran (coverage, VertexSkeleton W014):
%   % 20009 (a clockwise square and a 3-column input are errors) and 20010
%   % (a long hexagon ends in a line segment, with hand-worked cuts and the
%   % warning that the last cut differs from the predicted one)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - B029 fixed: TEST case 20010 now expects no warning; new BUG case
%   % 90001 (four shapes, none warns; the wide rectangle's last cut by hand)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new BUG case 90002: a box turned to 101 angles no longer stops with
%   % complex angles (VertexSkeleton B038, found by MapGenClassLibrary);
%   % it also checks the new flatCut output (Q178 A)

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

%% DEMO case: Vertex skeleton of a convex shape with a vertical wall
figNum = 10001;
titleString = sprintf('DEMO case: Vertex skeleton of a convex shape with a vertical wall');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The shape: its corners in order (counter-clockwise), one row per corner,
% columns x and y, with the first corner repeated at the end to close it
vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;

% The call, exactly as you would type it:
%   vertices - the corners of the convex shape, defined above
%   FigNum   - the figure to plot into (leave it out for no plot)
[new_vertices, new_projection_vectors, cut_distance] = fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(vertices, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(iscell(new_vertices));
assert(iscell(new_projection_vectors));
assert(isnumeric(cut_distance));

% Check variable sizes
num_nested = 3; % This is the number of nested figures within the vertex skeleton
assert(length(new_vertices)==num_nested);
assert(length(new_projection_vectors)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);

% Make sure plot opened up: this case's figure has axes in it. (Do not
% check gcf: in hidden runs MATLAB can make an earlier figure current.)
assert(~isempty(findobj(figHandle,'Type','axes')));

% Make a plot of nested cuts? (switched off)
if 1==0
    figure(4747);
    grid on
    grid minor
    hold on
    axis equal

    for cut = 0:0.5:cut_distance(end)

        % Find the shape that is less than or equal to the cut
        shape_index = find(cut_distance<=cut,1,'last');

        % Grab vertices to start from, cut to start from
        starting_vertices = new_vertices{shape_index};
        starting_cut = cut_distance(shape_index);

        % Calculate projection distance
        projection_distance = cut - starting_cut;

        % Determine final vertices
        final_vertices = starting_vertices + new_projection_vectors{shape_index}*projection_distance;

        % Plot results
        plot(final_vertices(:,1),final_vertices(:,2),'r.-','Linewidth',2,'Markersize',20);
    end
end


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

%% TEST case: Non-normal wall shrinking
figNum = 20001;
titleString = sprintf('TEST case: Non-normal wall shrinking');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% this polytope has a vertical wall
vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
[new_vertices, new_projection_vectors, cut_distance] = fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(vertices,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(iscell(new_vertices));
assert(iscell(new_projection_vectors));
assert(isnumeric(cut_distance));

% Check variable sizes
num_nested = 3; % This is the number of nested figures within the vertex skeleton
assert(length(new_vertices)==num_nested);
assert(length(new_projection_vectors)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Square - will have 2 nested solutions
figNum = 20002;
titleString = sprintf('TEST case: Square - will have 2 nested solutions');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 1 0; 1 1; 0 1; 0 0]*10;
[new_vertices, new_projection_vectors, cut_distance] = fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(vertices,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% assert that final vertices are within 5% error of having the same x
% position
final_vertices = new_vertices{end}(1,:);
expected_final_vertices = [5 5];
error_tolerance = 0.05;
vertical_error = sum(sum((final_vertices - expected_final_vertices).^2,1).^0.5,2);
% note this error is currently about 33% as of the commit this line was
% added
assert(vertical_error <= error_tolerance,['Expected and actual final points are: ',...
    '\n\t(%d,%d)  (expected) \n\t(%d,%d) (actual) \nyielding a vertical error of %d. Error tolerance was %d.\n'],...
    expected_final_vertices(1,1), expected_final_vertices(1,2),...
    final_vertices(1,1),final_vertices(1,2),vertical_error,error_tolerance);

% Check variable types
assert(iscell(new_vertices));
assert(iscell(new_projection_vectors));
assert(isnumeric(cut_distance));

% Check variable sizes
num_nested = 2; % This is the number of nested figures within the vertex skeleton
assert(length(new_vertices)==num_nested);
assert(length(new_projection_vectors)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Wide rectangle
figNum = 20003;
titleString = sprintf('TEST case: Wide rectangle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 1 0; 1 0.5; 0 0.5; 0 0]*10;
[new_vertices, new_projection_vectors, cut_distance] = fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(vertices,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% assert that final vertices are within 5% error of having the same x
% position
final_vertices = new_vertices{end}(1,:);
expected_final_vertices = [5 2.5];
error_tolerance = 0.05;
vertical_error = sum(sum((final_vertices - expected_final_vertices).^2,1).^0.5,2);
% note this error is currently about 33% as of the commit this line was
% added
assert(vertical_error <= error_tolerance,['Expected and actual final points are: ',...
    '\n\t(%d,%d)  (expected) \n\t(%d,%d) (actual) \nyielding a vertical error of %d. Error tolerance was %d.\n'],...
    expected_final_vertices(1,1), expected_final_vertices(1,2),...
    final_vertices(1,1),final_vertices(1,2),vertical_error,error_tolerance);

% Check variable types
assert(iscell(new_vertices));
assert(iscell(new_projection_vectors));
assert(isnumeric(cut_distance));

% Check variable sizes
num_nested = 3; % This is the number of nested figures within the vertex skeleton
assert(length(new_vertices)==num_nested);
assert(length(new_projection_vectors)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Tall rectangle
figNum = 20004;
titleString = sprintf('TEST case: Tall rectangle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 0.5 0; 0.5 1; 0 1; 0 0]*10;
[new_vertices, new_projection_vectors, cut_distance] = fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(vertices,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% assert that final vertices are within 5% error of having the same x
% position
final_vertices = new_vertices{end}(1,:);
expected_final_vertices = [2.5 5];
error_tolerance = 0.05;
vertical_error = sum(sum((final_vertices - expected_final_vertices).^2,1).^0.5,2);
% note this error is currently about 33% as of the commit this line was
% added
assert(vertical_error <= error_tolerance,['Expected and actual final points are: ',...
    '\n\t(%d,%d)  (expected) \n\t(%d,%d) (actual) \nyielding a vertical error of %d. Error tolerance was %d.\n'],...
    expected_final_vertices(1,1), expected_final_vertices(1,2),...
    final_vertices(1,1),final_vertices(1,2),vertical_error,error_tolerance);

% Check variable types
assert(iscell(new_vertices));
assert(iscell(new_projection_vectors));
assert(isnumeric(cut_distance));

% Check variable sizes
num_nested = 3; % This is the number of nested figures within the vertex skeleton
assert(length(new_vertices)==num_nested);
assert(length(new_projection_vectors)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Goofy polytope
figNum = 20005;
titleString = sprintf('TEST case: Goofy polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 10 0; 5 15; 4 17; 1 13; 0 5; 0 0];
[new_vertices, new_projection_vectors, cut_distance] = fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(vertices,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(iscell(new_vertices));
assert(iscell(new_projection_vectors));
assert(isnumeric(cut_distance));

% Check variable sizes
num_nested = 5; % This is the number of nested figures within the vertex skeleton
assert(length(new_vertices)==num_nested);
assert(length(new_projection_vectors)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Random polytope calculation
figNum = 20006;
titleString = sprintf('TEST case: Random polytope calculation');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

rng(1); % Set the random number generator

% Set up polytopes
load('testData_fcn_VSkel_plotPolytopes.mat','polytopes','polytopes2');

% Pick a random polytope
Npolys = length(polytopes);
rand_poly = 1+floor(rand*Npolys);
shrinker = polytopes(rand_poly);

% Do skeleton calculation
[new_vertices, new_projection_vectors, cut_distance] = fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(shrinker.vertices,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(iscell(new_vertices));
assert(iscell(new_projection_vectors));
assert(isnumeric(cut_distance));

% Check variable sizes
num_nested = length(new_vertices); % This is the number of nested figures within the vertex skeleton
assert(length(new_vertices)==num_nested);
assert(length(new_projection_vectors)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

% A second figure for this case: the shape at many cuts, found from the
% skeleton by hand
secondFigHandle = figure(20106); clf(secondFigHandle);
secondAxesHandle = axes(secondFigHandle);
axis(secondAxesHandle, 'equal');
hold(secondAxesHandle, 'on');

edge_cut_step = 0.002;
for cut = edge_cut_step:edge_cut_step:(shrinker.max_radius+edge_cut_step)

    % Find the shape that is less than or equal to the cut
    shape_index = find(cut_distance<=cut,1,'last');

    % Grab vertices to start from, cut to start from
    starting_vertices = new_vertices{shape_index};
    starting_cut = cut_distance(shape_index);

    % Calculate projection distance
    projection_distance = cut - starting_cut;

    % Determine final vertices
    final_vertices = starting_vertices + new_projection_vectors{shape_index}*projection_distance;

    % Plot results
    plot(secondAxesHandle, final_vertices(:,1),final_vertices(:,2),'.-','Linewidth',2,'Markersize',20);
end
sgtitle(secondFigHandle, [titleString ': the shape at many cuts'], 'Interpreter','none');

% Calling forms: the older positional form and the Name=Value form

%% TEST case: Old positional and new Name=Value calls give the same results
figNum = 20007;
titleString = sprintf('TEST case: Old positional and new Name=Value calls give the same results');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 10 0; 5 15; 4 17; 1 13; 0 5; 0 0];

% Without the optional input
[verticesOld, vectorsOld, cutOld] = fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(vertices);
[verticesNew, vectorsNew, cutNew] = fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(vertices, FigNum=[]);
assert(isequal(verticesOld,verticesNew));
assert(isequal(vectorsOld,vectorsNew));
assert(isequal(cutOld,cutNew));

% Empty figure number, positional form
[verticesOld, vectorsOld, cutOld] = fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(vertices, []);
assert(isequal(verticesOld,verticesNew));
assert(isequal(vectorsOld,vectorsNew));
assert(isequal(cutOld,cutNew));

% Fast mode, both forms
[verticesOld, vectorsOld, cutOld] = fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(vertices, -1);
[verticesNew, vectorsNew, cutNew] = fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(vertices, FigNum=-1);
assert(isequal(verticesOld,verticesNew));
assert(isequal(vectorsOld,vectorsNew));
assert(isequal(cutOld,cutNew));

% With a figure, both forms
[verticesOld, vectorsOld, cutOld] = fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(vertices, figNum);
[verticesNew, vectorsNew, cutNew] = fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(vertices, FigNum=figNum);
assert(isequal(verticesOld,verticesNew));
assert(isequal(vectorsOld,vectorsNew));
assert(isequal(cutOld,cutNew));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: An input given both ways is an error
figNum = 20008;
titleString = sprintf('TEST case: An input given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;

% The figure number given both as the positional fig_num and as FigNum
flagErrored = false;
try
    fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(vertices, figNum, FigNum=figNum);
catch
    flagErrored = true;
end
assert(flagErrored);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Wrong vertices are errors
figNum = 20009;
titleString = sprintf('TEST case: Wrong vertices are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Each bad input, and the text its error message must contain ('' means
% any error will do: the message comes from DebugTools)
badCases = {
    [0 0; 0 1; 1 1; 1 0; 0 0]*10,      'counter-clockwise';  % a clockwise square
    [0 0 0; 1 0 0; 1 1 0; 0 0 0],      ''};                  % three columns, not two
for ith_case = 1:size(badCases,1)
    flagErrored = false;
    try
        fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(badCases{ith_case,1}, FigNum=[]);
    catch ME
        flagErrored = true;
        assert(contains(ME.message, badCases{ith_case,2}));
    end
    assert(flagErrored);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A long hexagon ends in a line segment
% Worked out by hand (VertexSkeleton W014). The hexagon's left and right
% tips are right angles, and its other four corners are 135 degrees. Its
% four slanted walls vanish together at a cut of 1, leaving the line
% segment from (sqrt(2)-1, 1) to (5-sqrt(2), 1). That segment then shrinks
% to its middle, (2, 1), after a further cut of half its length, 3-sqrt(2):
% a total cut of 4-sqrt(2). The function's own check predicts the same
% last cut (largest inscribed circle, radius 1, plus half the segment), so
% it does not warn. (Before B029 was fixed it warned here.)
figNum = 20010;
titleString = sprintf('TEST case: A long hexagon ends in a line segment');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vertices = [0 0; 4 0; 5 1; 4 2; 0 2; -1 1; 0 0];

% The warning is checked with lastwarn, so warnings are switched on for
% this call (a test runner may have switched them off), then put back
oldWarningState = warning('on','all');
lastwarn('');
[new_vertices, new_projection_vectors, cut_distance] = fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(vertices, FigNum=[]);
warningText = lastwarn;
warning(oldWarningState);

% Three shapes: the hexagon, the segment, the point
assert(length(new_vertices)==3);
assert(length(new_projection_vectors)==3);
assert(max(abs(cut_distance - [0; 1; 4-sqrt(2)]))<1E-10);
assert(max(abs(new_vertices{2} - [5-sqrt(2) 1; sqrt(2)-1 1; 5-sqrt(2) 1]),[],'all')<1E-10);
assert(max(abs(new_vertices{3} - [2 1; 2 1]),[],'all')<1E-10);
assert(isempty(warningText));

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

% this polytope has a vertical wall
vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
[new_vertices, new_projection_vectors, cut_distance] = fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(vertices, FigNum=[]);

% Check variable types
assert(iscell(new_vertices));
assert(iscell(new_projection_vectors));
assert(isnumeric(cut_distance));

% Check variable sizes
num_nested = 3; % This is the number of nested figures within the vertex skeleton
assert(length(new_vertices)==num_nested);
assert(length(new_projection_vectors)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% this polytope has a vertical wall
vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
[new_vertices, new_projection_vectors, cut_distance] = fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(vertices, FigNum=-1);

% Check variable types
assert(iscell(new_vertices));
assert(iscell(new_projection_vectors));
assert(isnumeric(cut_distance));

% Check variable sizes
num_nested = 3; % This is the number of nested figures within the vertex skeleton
assert(length(new_vertices)==num_nested);
assert(length(new_projection_vectors)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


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

%% BUG case 90001: a shape that ends in a line segment does not warn (VertexSkeleton B029)
% The check of the final cut used the first shape's largest edge cut as
% its prediction, which is wrong whenever the walls change before the end,
% so it warned for correct results. It now predicts from the largest
% inscribed circle. None of these four shapes may warn: the long hexagon
% (which warned), a wide rectangle and a long trapezoid (both end in a
% segment), and a triangle (ends in a point).
figNum = 90001;
titleString = sprintf('BUG case 90001: a shape that ends in a line segment does not warn');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

testShapes = {...
    [0 0; 4 0; 5 1; 4 2; 0 2; -1 1; 0 0], ... % the long hexagon
    [0 0; 6 0; 6 2; 0 2; 0 0], ...            % a wide rectangle
    [0 0; 10 0; 8 2; 1 2; 0 0], ...           % a long trapezoid
    [0 0; 3 0; 1 2; 0 0]};                    % a triangle
oldWarningState = warning('on','all');
for ith_shape = 1:length(testShapes)
    lastwarn('');
    [~, ~, cut_distance] = fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(testShapes{ith_shape}, FigNum=[]);
    assert(isempty(lastwarn), 'Shape %d warned: %s', ith_shape, lastwarn);
    assert(cut_distance(end) > 0);
end
warning(oldWarningState);

% The wide rectangle's last cut is worked out by hand: its long walls meet
% at a cut of 1, leaving a segment of length 4, whose middle is reached at
% a further cut of 2
[~, ~, cut_distance] = fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(testShapes{2}, FigNum=[]);
assert(abs(cut_distance(end) - 3)<1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% BUG case 90002: a turned box does not stop (VertexSkeleton B038)
% At 37 of these 101 turns of a 2 x 1 box, the angles came out complex and
% the function stopped at its input check. By hand: the long walls meet at a
% cut of 0.5, leaving a line of length 1, whose middle is reached at 1.
figNum = 90002;
titleString = sprintf('BUG case 90002: a turned box does not stop (VertexSkeleton B038)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

box = [0 0; 2 0; 2 1; 0 1; 0 0];
for turnAngle = linspace(0,2*pi,101)
    turnedBox = box*[cos(turnAngle) sin(turnAngle); -sin(turnAngle) cos(turnAngle)];
    [~, ~, cut_distance, flatCut] = fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(turnedBox, FigNum=-1);
    assert(max(abs(cut_distance(:) - [0; 0.5; 1]))<1E-10);
    assert(abs(flatCut - 0.5)<1E-10); % the box is flat at 0.5
end

% A square ends as a point: flat at its last cut
[~, ~, cut_distance, flatCut] = fcn_VSkel_polytopeFindVertexSkeleton_2DConvex([0 0; 2 0; 2 2; 0 2; 0 0], FigNum=-1);
assert(abs(flatCut - 1)<1E-10 && abs(cut_distance(end) - 1)<1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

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
%  |_|  |_|\__,_|_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
