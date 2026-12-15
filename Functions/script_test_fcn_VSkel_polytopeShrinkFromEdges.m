% script_test_fcn_VSkel_polytopeShrinkFromEdges.m
% tests fcn_VSkel_polytopeShrinkFromEdges.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2021_08_02 by Sean Brennan
% - first written by S. Brennan within MapGen library
%
% 2025_04_29 by Sean Brennan
% - updated main script for VSkel library implementation
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - B008, D010, D011: every case moved to the new outputs,
%   % [shrunk_polytopes, cut_distance, vertexSkeleton], from the
%   % non-convex vertex skeleton. Cuts past the end of the skeleton now
%   % return an empty array (or the collapse point, with
%   % flag_keepCollapsed). Figures are checked by handle (findall), not gcf.
% - Added BUG cases 90001-90004: a non-convex shape that splits into two
%   % pieces, flag_keepCollapsed, the fast variant, and the old skeleton
%   % input being refused.
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - moved to test script template v1.2 (VertexSkeleton W003, D019): DEMO,
%   % TEST, FAST, BUG and fail sections; 5-digit figure numbers; plots
%   % checked in the case's own figure, not gcf
%   % * The five "Demonstration Examples" (old figures 9001-9005) are DEMO
%   %   % 10001-10005. The three plotting "Basic testing examples" (1001-1003)
%   %   % are TEST 20001-20003. The two no-figure square cases (both were
%   %   % figure 1004) are FAST 80001 (empty fig_num) and 80002 (fig_num=-1),
%   %   % and the speed comparison (1006) is FAST 80003. BUG cases
%   %   % 90001-90004 keep their numbers and text.
%   % * "Make sure plot opened up" now checks that the case's own figure
%   %   % has axes in it, instead of only that a figure with that number
%   %   % exists
%   % * length(x)==1 checks are written isscalar(x) (same meaning; Code
%   %   % Analyzer advice). The unused polytopes2 is no longer loaded.
%   % * No fail conditions yet; nothing dropped
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the function now takes CutDistance=..., VertexSkeleton=...,
%   % KeepCollapsed=... and FigNum=... (VertexSkeleton W006, D020): the
%   % DEMO calls and FAST cases 80001 and 80002 use the new form; new TEST
%   % cases 20004 (old and new forms give the same results, for each of
%   % the old form's five calls) and 20005 (an input given both ways is an
%   % error)
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST case 20006: a skeleton in the old closed-loop form (before
%   % Vertices and Faces, VertexSkeleton W010, D016) is an error
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST case 20007 for plot lines no test ran (coverage,
%   % VertexSkeleton W014): the plot of a kept point, with the skeleton
%   % given, into an empty figure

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

%% DEMO case: A shape with a vertical wall keeps the wall vertical
figNum = 10001;
titleString = sprintf('DEMO case: A shape with a vertical wall keeps the wall vertical');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% This polytope has a vertical wall: the x positions of the 1st and 4th
% vertices are equal
vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
assert(vertices(1,1) == vertices(4,1));
test_polytope.vertices = vertices;

% Fill in the other fields of the polytope from its vertices field
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);

% The call, exactly as you would type it:
%   test_polytope - the polytope to shrink, defined above
%   edge_cut      - how far every edge moves inward (here a small cut, 0.1)
%   FigNum        - the figure to plot into (omit it for no plot)
edge_cut = 0.1;
[shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, edge_cut, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(isstruct(shrunk_polytopes));
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
num_nested = 3; % This is the number of nested figures within the vertex skeleton
assert(isscalar(shrunk_polytopes));
assert(length(vertexSkeleton)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);

% Make sure plot opened up: this case's figure has axes in it. (Do not
% check gcf: in hidden runs MATLAB can make an earlier figure current.)
assert(~isempty(findobj(figHandle,'Type','axes')));

% Extract the new vertices, and check that they are within 5% error of
% having the same x position
new_vertices = shrunk_polytopes.vertices;
error_tolerance = 0.05;
vertical_error = abs(new_vertices(1,1)-new_vertices(4,1))/new_vertices(4,1);
assert(vertical_error <= error_tolerance,['Wall should be vertical but x positions of start and end point',...
    ' were %d and %d yielding a vertical error of %d. Error tolerance was %d.\n'],...
    new_vertices(1,1),new_vertices(4,1),vertical_error,error_tolerance);

%% DEMO case: A large cut keeps a convex shape convex
% (Old title: "failing case 2: concave polytope produced". The case
% checks that no concave polytope is produced.)
figNum = 10002;
titleString = sprintf('DEMO case: A large cut keeps a convex shape convex');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% This polytope is convex
vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
test_polytope.vertices = vertices;

% Fill in the other fields of the polytope from its vertices field
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);

% For automatic testing only: check that the polytope is convex to start
[angles, ~, ~] = fcn_VSkel_polytopeFindVertexAngles(test_polytope.vertices);
interior_angles = 180-angles*180/pi;
assert(~any(interior_angles>180));

% The call, exactly as you would type it:
%   test_polytope - the polytope to shrink, defined above
%   edge_cut      - how far every edge moves inward (here a large cut, 3.6)
%   FigNum        - the figure to plot into (omit it for no plot)
edge_cut = 3.6;
[shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, edge_cut, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(isstruct(shrunk_polytopes));
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
num_nested = 3; % This is the number of nested figures within the vertex skeleton
assert(isscalar(shrunk_polytopes));
assert(length(vertexSkeleton)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

% Extract the new vertices, and check that the polytope is convex after
% shrinking
new_vertices = shrunk_polytopes.vertices;
[new_angles, ~, ~] = fcn_VSkel_polytopeFindVertexAngles(new_vertices);
new_interior_angles = 180-new_angles*180/pi;
assert(~any(new_interior_angles>180),['All interior angles must be < 180 ',...
    'polytope to be convex']);

%% DEMO case: A cut larger than the shape leaves nothing
% (Old title: "failing case 3: NaN angles produced".)
% The cut, 4, is larger than the polytope can take (it collapses to a
% point at a cut of about 3.72), so nothing is left: an empty array.
figNum = 10003;
titleString = sprintf('DEMO case: A cut larger than the shape leaves nothing');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% This polytope is convex
vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
test_polytope.vertices = vertices;

% Fill in the other fields of the polytope from its vertices field
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);

% For automatic testing only: check that the polytope is convex to start
[angles, ~, ~] = fcn_VSkel_polytopeFindVertexAngles(test_polytope.vertices);
interior_angles = 180-angles*180/pi;
assert(~any(interior_angles>180));

% The call, exactly as you would type it:
%   test_polytope - the polytope to shrink, defined above
%   edge_cut      - how far every edge moves inward (here 4, larger than
%                   the shape is)
%   FigNum        - the figure to plot into (omit it for no plot)
edge_cut = 4;
[shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, edge_cut, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(isstruct(shrunk_polytopes));
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
num_nested = 3; % This is the number of nested figures within the vertex skeleton
assert(isempty(shrunk_polytopes));
assert(length(vertexSkeleton)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: Repeated cuts of one shape
figNum = 10004;
titleString = sprintf('DEMO case: Repeated cuts of one shape');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 0.4 0.1; 1 1; 0 1; 0 0]*5;
test_polytope.vertices = vertices;

% Fill in the other fields of the polytope from its vertices field
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);

% The call, exactly as you would type it, once per cut:
%   test_polytope - the polytope to shrink, defined above
%   edge_cut      - how far every edge moves inward (0.1, 0.2, ... 2)
%   FigNum        - the figure to plot into (omit it for no plot)
step =  0.1;
for edge_cut = step:step:2
    [shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, edge_cut, FigNum=figNum);
end

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(isstruct(shrunk_polytopes));
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
num_nested = 3; % This is the number of nested figures within the vertex skeleton
assert(isempty(shrunk_polytopes)); % The last cut, 2, is past the collapse point (about 1.74)
assert(length(vertexSkeleton)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: Repeated cuts of a random polytope
figNum = 10005;
titleString = sprintf('DEMO case: Repeated cuts of a random polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

rng(1);

% Load a set of polytopes saved for testing
load('testData_fcn_VSkel_plotPolytopes.mat','polytopes');

% Pick a random polytope
Npolys = length(polytopes);
rand_poly = 1+floor(rand*Npolys);
shrinker = polytopes(rand_poly);

% The call, exactly as you would type it, once per cut:
%   shrinker - the polytope to shrink, picked above
%   edge_cut - how far every edge moves inward (in steps of 0.01, up to
%              two thirds of the polytope's largest radius)
%   FigNum   - the figure to plot into (omit it for no plot)
edge_cut_step = 0.01;
for edge_cut = edge_cut_step:edge_cut_step:(shrinker.max_radius/1.5+edge_cut_step)
    [shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges(shrinker, edge_cut, FigNum=figNum);
end

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(isstruct(shrunk_polytopes));
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
num_nested = 5; % This is the number of nested figures within the vertex skeleton
assert(length(vertexSkeleton)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);

% Make sure plot opened up: this case's figure has axes in it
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

%% TEST case: A square, small cut
figNum = 20001;
titleString = sprintf('TEST case: A square, small cut');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 1 0; 1 1; 0 1; 0 0]*5;
% vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
test_polytope.vertices = vertices;

% Fill in the other fields of the polytope from its vertices field
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);

edge_cut = 0.1;
[shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges( test_polytope,edge_cut,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(shrunk_polytopes));
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
num_nested = 2; % This is the number of nested figures within the vertex skeleton
assert(isscalar(shrunk_polytopes));
assert(length(vertexSkeleton)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);

% Check values: every edge moved in by 0.1
assert(max(abs(shrunk_polytopes.vertices - [0.1 0.1; 4.9 0.1; 4.9 4.9; 0.1 4.9; 0.1 0.1]),[],'all') < 1E-10);
assert(abs(shrunk_polytopes.area - 4.8^2) < 1E-10);

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: A triangle, small cut
figNum = 20002;
titleString = sprintf('TEST case: A triangle, small cut');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 1 1; 0 1; 0 0]*5;
test_polytope.vertices = vertices;

% Fill in the other fields of the polytope from its vertices field
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);

edge_cut = 0.1;
[shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges(...
    test_polytope,edge_cut,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(shrunk_polytopes));
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
num_nested = 2; % This is the number of nested figures within the vertex skeleton
assert(isscalar(shrunk_polytopes));
assert(length(vertexSkeleton)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: A triangle with too big a cut
% The triangle collapses to a point at a cut of about 0.293; a cut of 2 is
% past that, so nothing is left: an empty array.
figNum = 20003;
titleString = sprintf('TEST case: A triangle with too big a cut');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 1 1; 0 1; 0 0];
test_polytope.vertices = vertices;

% Fill in the other fields of the polytope from its vertices field
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);

edge_cut = 2;
[shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges(...
    test_polytope,edge_cut,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(shrunk_polytopes));
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
num_nested = 2; % This is the number of nested figures within the vertex skeleton
assert(isempty(shrunk_polytopes));
assert(length(vertexSkeleton)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Old positional and new Name=Value calls give the same results
figNum = 20004;
titleString = sprintf('TEST case: Old positional and new Name=Value calls give the same results');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The output's cost field is a random number (filled in by
% fcn_VSkel_fillPolytopeFieldsFromVertices), so the random number
% generator is put back to the same state before each call: then every
% field, cost included, must match
rngState = rng;

% The "H" shape, which splits into two pieces at a cut of about 0.24
vertices = [5 4; 6 0; 10 0; 10 10; 6 10; 5 6; 4 10; 0 10; 0 0; 4 0; 5 4];
test_polytope = struct('vertices',vertices);
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope, 1);
edge_cut = 0.5;

% (shrinker, edge_cut): no options at all
rng(rngState); [shrunkNone, cutNone, skeletonNone] = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, edge_cut);

% (shrinker, edge_cut, fig_num), with fig_num empty and -1
rng(rngState); [shrunkOld, cutOld, skeletonOld] = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, edge_cut, []);
rng(rngState); [shrunkNew, cutNew, skeletonNew] = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, edge_cut, FigNum=[]);
assert(isequal(shrunkOld,shrunkNew,shrunkNone));
assert(isequal(cutOld,cutNew,cutNone));
assert(isequal(skeletonOld,skeletonNew,skeletonNone));
rng(rngState); [shrunkOld, cutOld, skeletonOld] = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, edge_cut, -1);
rng(rngState); [shrunkNew, cutNew, skeletonNew] = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, edge_cut, FigNum=-1);
assert(isequal(shrunkOld,shrunkNew,shrunkNone));
assert(isequal(cutOld,cutNew,cutNone));
assert(isequal(skeletonOld,skeletonNew,skeletonNone));

% (shrinker, edge_cut, cut_distance, vertexSkeleton)
rng(rngState); [shrunkOld, cutOld, skeletonOld] = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, edge_cut, cutNone, skeletonNone);
rng(rngState); [shrunkNew, cutNew, skeletonNew] = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, edge_cut, CutDistance=cutNone, VertexSkeleton=skeletonNone);
assert(isequal(shrunkOld,shrunkNew,shrunkNone));
assert(isequal(cutOld,cutNew,cutNone));
assert(isequal(skeletonOld,skeletonNew,skeletonNone));

% (shrinker, edge_cut, cut_distance, vertexSkeleton, fig_num), and the
% mixed call with the skeleton positional and FigNum named
rng(rngState); [shrunkOld, cutOld, skeletonOld] = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, edge_cut, cutNone, skeletonNone, -1);
rng(rngState); [shrunkNew, cutNew, skeletonNew] = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, edge_cut, CutDistance=cutNone, VertexSkeleton=skeletonNone, FigNum=-1);
assert(isequal(shrunkOld,shrunkNew,shrunkNone));
assert(isequal(cutOld,cutNew,cutNone));
assert(isequal(skeletonOld,skeletonNew,skeletonNone));
rng(rngState); [shrunkNew, cutNew, skeletonNew] = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, edge_cut, cutNone, skeletonNone, FigNum=-1);
assert(isequal(shrunkOld,shrunkNew,shrunkNone));
assert(isequal(cutOld,cutNew,cutNone));
assert(isequal(skeletonOld,skeletonNew,skeletonNone));

% A skeleton given positionally (with FigNum named) is really used, not
% calculated again: a square's skeleton, given with the H shape, changes
% the answer, and both forms give the same changed answer
squarePolytope = struct('vertices',[0 0; 1 0; 1 1; 0 1; 0 0]*5);
[~, squareCut, squareSkeleton] = fcn_VSkel_polytopeShrinkFromEdges(squarePolytope, 0.1, -1);
rng(rngState); shrunkOld = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, edge_cut, squareCut, squareSkeleton, FigNum=-1);
rng(rngState); shrunkNew = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, edge_cut, CutDistance=squareCut, VertexSkeleton=squareSkeleton, FigNum=-1);
assert(isequal(shrunkOld,shrunkNew));
assert(~isequal(shrunkOld,shrunkNone));

% (shrinker, edge_cut, cut_distance, vertexSkeleton, flag_keepCollapsed,
% fig_num): a cut past the end, where the flag changes the answer
for flagKeep = [0 1]
    rng(rngState); [shrunkOld, cutOld, skeletonOld] = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, 9, [], [], flagKeep, -1);
    rng(rngState); [shrunkNew, cutNew, skeletonNew] = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, 9, KeepCollapsed=flagKeep, FigNum=-1);
    assert(isequal(shrunkOld,shrunkNew));
    assert(isequal(cutOld,cutNew,cutNone));
    assert(isequal(skeletonOld,skeletonNew,skeletonNone));
    assert(length(shrunkNew)==2*flagKeep); % two points with the flag, nothing without
end

% With a figure: both forms plot into the figure given
rng(rngState); [shrunkOld, cutOld, skeletonOld] = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, edge_cut, figNum);
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(findobj(figHandle,'Type','axes')));
close(figHandle);
rng(rngState); [shrunkNew, cutNew, skeletonNew] = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, edge_cut, FigNum=figNum);
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(findobj(figHandle,'Type','axes')));
close(figHandle);
assert(isequal(shrunkOld,shrunkNew,shrunkNone));
assert(isequal(cutOld,cutNew,cutNone));
assert(isequal(skeletonOld,skeletonNew,skeletonNone));

%% TEST case: An input given both ways is an error
figNum = 20005;
titleString = sprintf('TEST case: An input given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vertices = [0 0; 1 0; 1 1; 0 1; 0 0]*5;
test_polytope = struct('vertices',vertices);
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);
[~, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, 0.1, -1);

% Each call gives one input both ways. The error must be the function's
% own "given twice" error, not some other one.
badCalls = {
    @() fcn_VSkel_polytopeShrinkFromEdges(test_polytope, 0.1, figNum, FigNum=figNum)
    @() fcn_VSkel_polytopeShrinkFromEdges(test_polytope, 0.1, cut_distance, vertexSkeleton, CutDistance=cut_distance)
    @() fcn_VSkel_polytopeShrinkFromEdges(test_polytope, 0.1, cut_distance, vertexSkeleton, VertexSkeleton=vertexSkeleton)
    @() fcn_VSkel_polytopeShrinkFromEdges(test_polytope, 0.1, cut_distance, vertexSkeleton, -1, FigNum=-1)
    @() fcn_VSkel_polytopeShrinkFromEdges(test_polytope, 0.1, cut_distance, vertexSkeleton, 1, -1, KeepCollapsed=1)
    };
for ith_call = 1:length(badCalls)
    flag_errored = false;
    errorText = '(no error)';
    try
        badCalls{ith_call}();
    catch ME
        flag_errored = contains(ME.message,'given twice');
        errorText = ME.message;
    end
    assert(flag_errored, 'Bad call %d did not give the "given twice" error: %s', ith_call, errorText);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A skeleton in the old closed-loop form is an error
figNum = 20006;
titleString = sprintf('TEST case: A skeleton in the old closed-loop form is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The skeleton's pieces are now Vertices, Faces and cut vectors (W010). A
% skeleton with the old lower-case vertices field (closed loops) is
% refused with a message that names the fields needed.
vertices = [0 0; 1 0; 1 1; 0 1; 0 0]*5;
test_polytope = struct('vertices',vertices);
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);
oldSkeleton = struct('polytope',struct('vertices',vertices, ...
    'vector_direction_of_unit_cut',[1 1; -1 1; -1 -1; 1 -1; 1 1], 'min_cut',2.5));
flag_errored = false;
try
    fcn_VSkel_polytopeShrinkFromEdges(test_polytope, 0.1, CutDistance=0, VertexSkeleton=oldSkeleton);
catch ME
    flag_errored = true;
    assert(contains(ME.message,'Vertices, Faces and vector_direction_of_unit_cut'));
end
assert(flag_errored);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The plot of a kept point, with the skeleton given
% A 5 x 5 square shrunk by 2.6, past its end at 2.5, with KeepCollapsed=1:
% what is left is its center, (2.5, 2.5). The skeleton is given, so the
% function draws into an empty figure (it makes the axes) and shows the
% point with a marker (VertexSkeleton W014)
figNum = 20007;
titleString = sprintf('TEST case: The plot of a kept point, with the skeleton given');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 1 0; 1 1; 0 1; 0 0]*5;
test_polytope = struct('vertices',vertices);
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);
[~, squareCut, squareSkeleton] = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, 0.1, -1);
shrunk_polytopes = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, 2.6, CutDistance=squareCut, VertexSkeleton=squareSkeleton, KeepCollapsed=1, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

assert(isscalar(shrunk_polytopes));
assert(max(abs(shrunk_polytopes(1).vertices - [2.5 2.5; 2.5 2.5]),[],'all') < 1E-8);

% The point is drawn with a marker
pointLine = findobj(figHandle, 'Type', 'line', 'Marker', '.');
assert(isscalar(pointLine));
assert(max(abs([pointLine.XData(:); pointLine.YData(:)] - 2.5)) < 1E-8);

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

vertices = [0 0; 1 0; 1 1; 0 1; 0 0]*5;
% vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
test_polytope.vertices = vertices;

% Fill in the other fields of the polytope from its vertices field
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);

edge_cut = 0.1;
[shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges( test_polytope,edge_cut,FigNum=[]);

% Check variable types
assert(isstruct(shrunk_polytopes));
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
num_nested = 2; % This is the number of nested figures within the vertex skeleton
assert(isscalar(shrunk_polytopes));
assert(length(vertexSkeleton)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

vertices = [0 0; 1 0; 1 1; 0 1; 0 0]*5;
% vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
test_polytope.vertices = vertices;

% Fill in the other fields of the polytope from its vertices field
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);

edge_cut = 0.1;
[shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges( test_polytope,edge_cut,FigNum=-1);

% Check variable types
assert(isstruct(shrunk_polytopes));
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
num_nested = 2; % This is the number of nested figures within the vertex skeleton
assert(isscalar(shrunk_polytopes));
assert(length(vertexSkeleton)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figHandle = figure(figNum); clf(figHandle);
axesHandle = axes(figHandle);
axis(axesHandle, 'equal');
hold(axesHandle, 'on');

% Load a set of polytopes saved for testing
load('testData_fcn_VSkel_plotPolytopes.mat','polytopes');

% Pick a random polytope
Npolys = length(polytopes);
rand_poly = 1+floor(rand*Npolys);
shrinker = polytopes(rand_poly);

edge_cut = 0.1;
[~, cut_distance, vertexSkeleton] = ...
    fcn_VSkel_polytopeShrinkFromEdges(...
        shrinker,edge_cut,figNum);
sgtitle(figHandle, 'FAST mode comparisons', 'Interpreter','none');

edge_cut_step = 0.005;
iterations = (shrinker.max_radius/1.5+edge_cut_step)/edge_cut_step;

% Do calculation without pre-calculation
tic;
for edge_cut = edge_cut_step:edge_cut_step:(shrinker.max_radius/1.5+edge_cut_step)
    fcn_VSkel_polytopeShrinkFromEdges(...
        shrinker,edge_cut, -1);
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for edge_cut = edge_cut_step:edge_cut_step:(shrinker.max_radius/1.5+edge_cut_step)
    fcn_VSkel_polytopeShrinkFromEdges(shrinker,edge_cut, cut_distance, vertexSkeleton, -1);
end
fast_method = toc;

% Do calculation with pre-calculation and ONLY vertex calculations,
% FAST_MODE on
tic;
for edge_cut = edge_cut_step:edge_cut_step:(shrinker.max_radius/1.5+edge_cut_step)
    fcn_VSkel_polytopeShrinkFromEdges_fast(shrinker,edge_cut, cut_distance, vertexSkeleton, -1);
end
fastest_method = toc;

% Plot results as bar chart
figure(373737);
clf;
X = categorical({'No Reuse','Reuse Skeleton','Fast reuse'});
X = reordercats(X,{'No Reuse','Reuse Skeleton','Fast reuse'});
Y = [slow_method fast_method fastest_method]*1000/iterations;
bar(X,Y)
ylabel('Execution time (Milliseconds)')
fprintf(1,'Average time per call (ms): no reuse %.3f, reuse skeleton %.3f, fast reuse %.3f\n',Y(1),Y(2),Y(3));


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

%% BUG case 90001: B008, a non-convex shape that splits into two pieces
% Before B008 the function asked fcn_VSkel_polytopeFindVertexSkeleton for
% its old three outputs and errored, and it could only return one polytope.
% This "H" shape has two notches that meet at a cut of about 0.24, so the
% shape splits into a left and a right piece.
figNum = 90001;
titleString = sprintf('BUG case 90001: B008, a non-convex shape that splits into two pieces');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [5 4; 6 0; 10 0; 10 10; 6 10; 5 6; 4 10; 0 10; 0 0; 4 0; 5 4];
test_polytope.vertices = vertices;
% The shape is non-convex, so the is_nonconvex flag (1) is given
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope, 1);

edge_cut = 0.5;
[shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, edge_cut, figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Two pieces, each a true polygon, mirror images of each other
assert(length(shrunk_polytopes)==2);
assert(abs(shrunk_polytopes(1).area - shrunk_polytopes(2).area) < 1E-8);

% Hand check of the left piece: its outer edges moved in by 0.5, and its
% right tip at y = 5 lies on the notch edge from (4,0) to (5,4), x = 4 + y/4,
% moved left by 0.5 along that edge's normal: x = 5.25 - 0.5*sqrt(17)/4.
centroids = vertcat(shrunk_polytopes.mean); % one row per piece: [x y]
leftPiece = shrunk_polytopes(centroids(:,1) < 5);
assert(isscalar(leftPiece)); % exactly one piece lies left of x = 5
assert(abs(min(leftPiece.vertices(:,1)) - 0.5) < 1E-8);
assert(abs(min(leftPiece.vertices(:,2)) - 0.5) < 1E-8);
assert(abs(max(leftPiece.vertices(:,2)) - 9.5) < 1E-8);
tipX = 5.25 - 0.5*sqrt(17)/4;
assert(any(all(abs(leftPiece.vertices - [tipX 5]) < 1E-4, 2)));

% The skeleton given back can be passed in again: same result, no recompute
shrunk_again = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, edge_cut, cut_distance, vertexSkeleton, -1);
assert(isequal(shrunk_again(1).vertices, shrunk_polytopes(1).vertices));
assert(isequal(shrunk_again(2).vertices, shrunk_polytopes(2).vertices));

% Make sure plot opened up, with the two pieces drawn in it
h_fig = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(h_fig));
assert(numel(findall(h_fig,'Type','line')) >= 2);

%% BUG case 90002: B008, flag_keepCollapsed keeps the collapse points
% D011: by default, a cut past the end of the skeleton returns nothing;
% with flag_keepCollapsed = 1 the pieces are kept as the points they
% collapsed to.
figNum = 90002;
titleString = sprintf('BUG case 90002: B008, flag_keepCollapsed keeps the collapse points');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vertices = [0 0; 1 0; 1 1; 0 1; 0 0]*5;
test_polytope.vertices = vertices;
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);

% Default: nothing left
shrunk_polytopes = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, 2.6, [], [], 0, -1);
assert(isempty(shrunk_polytopes));

% With the flag: the center point, as a 2-row matrix
shrunk_polytopes = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, 2.6, [], [], 1, -1);
assert(isscalar(shrunk_polytopes));
assert(isequal(size(shrunk_polytopes(1).vertices),[2 2]));
assert(max(abs(shrunk_polytopes(1).vertices - [2.5 2.5; 2.5 2.5]),[],'all') < 1E-8);

% The H shape, past its end: two points, one per piece
vertices = [5 4; 6 0; 10 0; 10 10; 6 10; 5 6; 4 10; 0 10; 0 0; 4 0; 5 4];
test_polytope = struct('vertices',vertices);
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope, 1);
shrunk_polytopes = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, 9, [], [], 1, -1);
assert(length(shrunk_polytopes)==2);
assert(all(arrayfun(@(onePiece) size(onePiece.vertices,1), shrunk_polytopes)==2));

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% BUG case 90003: B008, the fast variant gives the same vertices
figNum = 90003;
titleString = sprintf('BUG case 90003: B008, the fast variant gives the same vertices');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vertices = [5 4; 6 0; 10 0; 10 10; 6 10; 5 6; 4 10; 0 10; 0 0; 4 0; 5 4];
test_polytope = struct('vertices',vertices);
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope, 1);

[shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, 1.5, -1);
[fast_polytopes, fast_cut_distance] = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 1.5, cut_distance, vertexSkeleton, -1);

% Same number of pieces, same vertices (in the same order: both
% functions keep the skeleton's order of pieces)
assert(isequal(fast_cut_distance, cut_distance));
assert(length(fast_polytopes)==length(shrunk_polytopes));
for ith_piece = 1:length(fast_polytopes)
    assert(max(abs(fast_polytopes(ith_piece).vertices - shrunk_polytopes(ith_piece).vertices),[],'all') < 1E-10);
end
% The fast variant fills only the vertices field
assert(isequal(fieldnames(fast_polytopes),{'vertices'}));

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% BUG case 90004: B008, the old 2DConvex skeleton input is refused
% D011 (Q017 A): only (cut_distance, vertexSkeleton) is accepted.
figNum = 90004;
titleString = sprintf('BUG case 90004: B008, the old 2DConvex skeleton input is refused');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vertices = [0 0; 1 0; 1 1; 0 1; 0 0]*5;
test_polytope = struct('vertices',vertices);
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);
[old_vertices, old_projection_vectors, old_cut_distance] = ...
    fcn_VSkel_polytopeFindVertexSkeleton_2DConvex(test_polytope.vertices, -1);

flag_errored = false;
try
    fcn_VSkel_polytopeShrinkFromEdges(test_polytope, 0.1, old_vertices, old_projection_vectors, old_cut_distance, []);
catch
    flag_errored = true;
end
assert(flag_errored);

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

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
