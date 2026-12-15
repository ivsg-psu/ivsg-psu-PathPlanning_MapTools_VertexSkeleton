% script_test_fcn_VSkel_polytopeShrinkFromEdges_fast.m
% tests fcn_VSkel_polytopeShrinkFromEdges_fast.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the code (VertexSkeleton W003, CL8)
%   % * The known results are taken from
%   %   % script_test_fcn_VSkel_polytopeShrinkFromEdges.m: a square cut by
%   %   % 0.1, a triangle cut past its collapse point, the "H" shape that
%   %   % splits into two pieces, and flag_keepCollapsed
%   % * The function never plots and checks no inputs; it accepts fig_num
%   %   % (empty or -1) only so its calls match the full version
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the function now takes CutDistance=..., VertexSkeleton=...,
%   % KeepCollapsed=... and FigNum=... (VertexSkeleton W006, D020): the
%   % DEMO's second call and FAST cases 80001 and 80002 use the new form;
%   % new TEST cases 20006 (old and new forms give the same results, for
%   % each of the old form's five calls) and 20007 (an input given both
%   % ways is an error)
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST case 20008: a polytope with a hole, given and returned in the
%   % field holes (VertexSkeleton W010 part 2)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST cases for lines no test ran (coverage, VertexSkeleton W014):
%   % 20009 (a negative cut is an error) and 20010 (separate pieces: a
%   % point kept from an earlier depth, and the holes field, worked out by
%   % hand)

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

%% DEMO case: Shrink a square, then reuse its skeleton for a second cut
figNum = 10001;
titleString = sprintf('DEMO case: Shrink a square, then reuse its skeleton for a second cut');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The shape: a 5 by 5 square, corners counter-clockwise, first corner
% repeated at the end. Only the vertices field is needed.
test_polytope.vertices = [0 0; 1 0; 1 1; 0 1; 0 0]*5;

% The first call, exactly as you would type it:
%   test_polytope - the polytope to shrink, defined above
%   edge_cut      - how far every edge moves inward (here 0.1)
% The function also gives back the vertex skeleton it calculated.
[shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 0.1);

% The second call reuses the skeleton, which skips the slow step:
%   CutDistance, VertexSkeleton - the skeleton from the first call
% (There is no FigNum here: this fast variant never plots.)
shrunk_again = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 1, CutDistance=cut_distance, VertexSkeleton=vertexSkeleton);

% The function does not plot, so the demo draws the results itself
axesHandle = axes(figHandle);
hold(axesHandle, 'on');
axis(axesHandle, 'equal');
plot(axesHandle, test_polytope.vertices(:,1), test_polytope.vertices(:,2), 'k-', 'LineWidth', 2);
plot(axesHandle, shrunk_polytopes.vertices(:,1), shrunk_polytopes.vertices(:,2), 'b-');
plot(axesHandle, shrunk_again.vertices(:,1), shrunk_again.vertices(:,2), 'r-');
legend(axesHandle, 'Original', 'Cut by 0.1', 'Cut by 1');

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(isstruct(shrunk_polytopes));
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
num_nested = 2; % This is the number of nested figures within the vertex skeleton
assert(isscalar(shrunk_polytopes));
assert(isscalar(shrunk_again));
assert(length(vertexSkeleton)==num_nested);
assert(length(cut_distance(:,1))==num_nested);

% Check variable values: every edge moved in by 0.1, then by 1
assert(max(abs(shrunk_polytopes.vertices - [0.1 0.1; 4.9 0.1; 4.9 4.9; 0.1 4.9; 0.1 0.1]),[],'all') < 1E-10);
assert(max(abs(shrunk_again.vertices - [1 1; 4 1; 4 4; 1 4; 1 1]),[],'all') < 1E-10);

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

%% TEST case: A square, small cut, only the vertices field
figNum = 20001;
titleString = sprintf('TEST case: A square, small cut, only the vertices field');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

test_polytope.vertices = [0 0; 1 0; 1 1; 0 1; 0 0]*5;
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);

[shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 0.1);

% Every edge moved in by 0.1 (the same result as the full version's TEST
% case 20001)
assert(isscalar(shrunk_polytopes));
assert(max(abs(shrunk_polytopes.vertices - [0.1 0.1; 4.9 0.1; 4.9 4.9; 0.1 4.9; 0.1 0.1]),[],'all') < 1E-10);

% The fast variant fills only the vertices field
assert(isequal(fieldnames(shrunk_polytopes),{'vertices'}));

% The skeleton given back is the one the full version gives back
[~, full_cut_distance, full_vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, 0.1, -1);
assert(isequal(cut_distance, full_cut_distance));
assert(length(vertexSkeleton)==length(full_vertexSkeleton));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A triangle with too big a cut leaves nothing
% The triangle collapses to a point at a cut of about 0.293; a cut of 2 is
% past that, so nothing is left: a 0-by-0 structure array with the field
% vertices (the function's header).
figNum = 20002;
titleString = sprintf('TEST case: A triangle with too big a cut leaves nothing');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

test_polytope.vertices = [0 0; 1 1; 0 1; 0 0];
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);

shrunk_polytopes = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 2);

assert(isstruct(shrunk_polytopes));
assert(isempty(shrunk_polytopes));
assert(isequal(fieldnames(shrunk_polytopes),{'vertices'}));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A non-convex H shape splits into two pieces
% This "H" shape has two notches that meet at a cut of about 0.24, so the
% shape splits into a left and a right piece (the full version's BUG case
% 90001).
figNum = 20003;
titleString = sprintf('TEST case: A non-convex H shape splits into two pieces');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vertices = [5 4; 6 0; 10 0; 10 10; 6 10; 5 6; 4 10; 0 10; 0 0; 4 0; 5 4];
test_polytope = struct('vertices',vertices);
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope, 1);

shrunk_polytopes = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 0.5);
assert(length(shrunk_polytopes)==2);

% Hand check of the left piece: its outer edges moved in by 0.5, and its
% right tip at y = 5 lies on the notch edge from (4,0) to (5,4), x = 4 + y/4,
% moved left by 0.5 along that edge's normal: x = 5.25 - 0.5*sqrt(17)/4.
meanX = arrayfun(@(onePiece) mean(onePiece.vertices(:,1)), shrunk_polytopes);
leftPiece = shrunk_polytopes(meanX < 5);
assert(isscalar(leftPiece)); % exactly one piece lies left of x = 5
assert(abs(min(leftPiece.vertices(:,1)) - 0.5) < 1E-8);
assert(abs(min(leftPiece.vertices(:,2)) - 0.5) < 1E-8);
assert(abs(max(leftPiece.vertices(:,2)) - 9.5) < 1E-8);
tipX = 5.25 - 0.5*sqrt(17)/4;
assert(any(all(abs(leftPiece.vertices - [tipX 5]) < 1E-4, 2)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: flag_keepCollapsed keeps the collapse points
% By default, a cut past the end of the skeleton returns nothing; with
% flag_keepCollapsed = 1 the pieces are kept as the points they collapsed
% to (the full version's BUG case 90002).
figNum = 20004;
titleString = sprintf('TEST case: flag_keepCollapsed keeps the collapse points');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

test_polytope.vertices = [0 0; 1 0; 1 1; 0 1; 0 0]*5;
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);

% Default: nothing left
shrunk_polytopes = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 2.6, [], [], 0, -1);
assert(isempty(shrunk_polytopes));

% With the flag: the center point, as a 2-row matrix
shrunk_polytopes = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 2.6, [], [], 1, -1);
assert(isscalar(shrunk_polytopes));
assert(isequal(size(shrunk_polytopes(1).vertices),[2 2]));
assert(max(abs(shrunk_polytopes(1).vertices - [2.5 2.5; 2.5 2.5]),[],'all') < 1E-8);

% The H shape, past its end: two points, one per piece
vertices = [5 4; 6 0; 10 0; 10 10; 6 10; 5 6; 4 10; 0 10; 0 0; 4 0; 5 4];
test_polytope = struct('vertices',vertices);
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope, 1);
shrunk_polytopes = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 9, [], [], 1, -1);
assert(length(shrunk_polytopes)==2);
assert(all(arrayfun(@(onePiece) size(onePiece.vertices,1), shrunk_polytopes)==2));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Reusing the skeleton gives the same vertices
figNum = 20005;
titleString = sprintf('TEST case: Reusing the skeleton gives the same vertices');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vertices = [5 4; 6 0; 10 0; 10 10; 6 10; 5 6; 4 10; 0 10; 0 0; 4 0; 5 4];
test_polytope = struct('vertices',vertices);
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope, 1);

% Without the skeleton: it is calculated inside
[shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 1.5);

% With the skeleton given back by the first call
[shrunk_again, cut_distance_again] = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 1.5, cut_distance, vertexSkeleton);

assert(isequal(cut_distance_again, cut_distance));
assert(length(shrunk_again)==length(shrunk_polytopes));
for ith_piece = 1:length(shrunk_polytopes)
    assert(isequal(shrunk_again(ith_piece).vertices, shrunk_polytopes(ith_piece).vertices));
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Old positional and new Name=Value calls give the same results
figNum = 20006;
titleString = sprintf('TEST case: Old positional and new Name=Value calls give the same results');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The "H" shape, which splits into two pieces at a cut of about 0.24
vertices = [5 4; 6 0; 10 0; 10 10; 6 10; 5 6; 4 10; 0 10; 0 0; 4 0; 5 4];
test_polytope = struct('vertices',vertices);
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope, 1);
edge_cut = 0.5;

% (shrinker, edge_cut): no options at all
[shrunkNone, cutNone, skeletonNone] = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, edge_cut);

% (shrinker, edge_cut, fig_num), with fig_num empty and -1
[shrunkOld, cutOld, skeletonOld] = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, edge_cut, []);
[shrunkNew, cutNew, skeletonNew] = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, edge_cut, FigNum=[]);
assert(isequal(shrunkOld,shrunkNew,shrunkNone));
assert(isequal(cutOld,cutNew,cutNone));
assert(isequal(skeletonOld,skeletonNew,skeletonNone));
[shrunkOld, cutOld, skeletonOld] = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, edge_cut, -1);
[shrunkNew, cutNew, skeletonNew] = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, edge_cut, FigNum=-1);
assert(isequal(shrunkOld,shrunkNew,shrunkNone));
assert(isequal(cutOld,cutNew,cutNone));
assert(isequal(skeletonOld,skeletonNew,skeletonNone));

% (shrinker, edge_cut, cut_distance, vertexSkeleton)
[shrunkOld, cutOld, skeletonOld] = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, edge_cut, cutNone, skeletonNone);
[shrunkNew, cutNew, skeletonNew] = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, edge_cut, CutDistance=cutNone, VertexSkeleton=skeletonNone);
assert(isequal(shrunkOld,shrunkNew,shrunkNone));
assert(isequal(cutOld,cutNew,cutNone));
assert(isequal(skeletonOld,skeletonNew,skeletonNone));

% (shrinker, edge_cut, cut_distance, vertexSkeleton, fig_num), and the
% mixed call with the skeleton positional and FigNum named
[shrunkOld, cutOld, skeletonOld] = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, edge_cut, cutNone, skeletonNone, -1);
[shrunkNew, cutNew, skeletonNew] = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, edge_cut, CutDistance=cutNone, VertexSkeleton=skeletonNone, FigNum=-1);
assert(isequal(shrunkOld,shrunkNew,shrunkNone));
assert(isequal(cutOld,cutNew,cutNone));
assert(isequal(skeletonOld,skeletonNew,skeletonNone));
[shrunkNew, cutNew, skeletonNew] = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, edge_cut, cutNone, skeletonNone, FigNum=-1);
assert(isequal(shrunkOld,shrunkNew,shrunkNone));
assert(isequal(cutOld,cutNew,cutNone));
assert(isequal(skeletonOld,skeletonNew,skeletonNone));

% A skeleton given positionally (with FigNum named) is really used, not
% calculated again: a square's skeleton, given with the H shape, changes
% the answer, and both forms give the same changed answer
squarePolytope = struct('vertices',[0 0; 1 0; 1 1; 0 1; 0 0]*5);
[~, squareCut, squareSkeleton] = fcn_VSkel_polytopeShrinkFromEdges_fast(squarePolytope, 0.1);
shrunkOld = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, edge_cut, squareCut, squareSkeleton, FigNum=-1);
shrunkNew = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, edge_cut, CutDistance=squareCut, VertexSkeleton=squareSkeleton, FigNum=-1);
assert(isequal(shrunkOld,shrunkNew));
assert(~isequal(shrunkOld,shrunkNone));

% (shrinker, edge_cut, cut_distance, vertexSkeleton, flag_keepCollapsed,
% fig_num): a cut past the end, where the flag changes the answer
for flagKeep = [0 1]
    [shrunkOld, cutOld, skeletonOld] = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 9, [], [], flagKeep, -1);
    [shrunkNew, cutNew, skeletonNew] = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 9, KeepCollapsed=flagKeep, FigNum=-1);
    assert(isequal(shrunkOld,shrunkNew));
    assert(isequal(cutOld,cutNew,cutNone));
    assert(isequal(skeletonOld,skeletonNew,skeletonNone));
    assert(length(shrunkNew)==2*flagKeep); % two points with the flag, nothing without
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: An input given both ways is an error
figNum = 20007;
titleString = sprintf('TEST case: An input given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

test_polytope = struct('vertices',[0 0; 1 0; 1 1; 0 1; 0 0]*5);
[~, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 0.1);

% Each call gives one input both ways. The error must be the function's
% own "given twice" error, not some other one.
badCalls = {
    @() fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 0.1, -1, FigNum=-1)
    @() fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 0.1, cut_distance, vertexSkeleton, CutDistance=cut_distance)
    @() fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 0.1, cut_distance, vertexSkeleton, VertexSkeleton=vertexSkeleton)
    @() fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 0.1, cut_distance, vertexSkeleton, -1, FigNum=-1)
    @() fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 0.1, cut_distance, vertexSkeleton, 1, -1, KeepCollapsed=1)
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

%% TEST case: A polytope with a hole: the holes field
figNum = 20008;
titleString = sprintf('TEST case: A polytope with a hole: the holes field');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The ring of the design's section 2: a 10 x 5 rectangle with a hole from
% 4 to 6 in x and 1 to 4 in y, clockwise (VertexSkeleton W010). The hole
% joins the outline at a cut of 0.5, leaving two 3 x 4 rectangles.
test_polytope = struct('vertices',[0 0; 10 0; 10 5; 0 5; 0 0], 'holes',{{[4 1; 4 4; 6 4; 6 1; 4 1]}});

% Cut by 0.25: one piece, the outer loop shrunk and the hole grown by 0.25
[shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 0.25);
assert(isscalar(shrunk_polytopes));
assert(isequal(sort(fieldnames(shrunk_polytopes)),{'holes';'vertices'}));
assert(max(abs(shrunk_polytopes(1).vertices - [0.25 0.25; 9.75 0.25; 9.75 4.75; 0.25 4.75; 0.25 0.25]),[],'all')<1E-10);
assert(iscell(shrunk_polytopes(1).holes) && isscalar(shrunk_polytopes(1).holes));
assert(max(abs(shrunk_polytopes(1).holes{1} - [3.75 0.75; 3.75 4.25; 6.25 4.25; 6.25 0.75; 3.75 0.75]),[],'all')<1E-10);

% Cut by 1 (the skeleton given back): two 2 x 3 rectangles, no holes, so
% no holes field, as for any polytope without holes
shrunk_polytopes = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 1, CutDistance=cut_distance, VertexSkeleton=vertexSkeleton);
assert(length(shrunk_polytopes)==2);
assert(isequal(fieldnames(shrunk_polytopes),{'vertices'}));
for ith_piece = 1:2
    theseVertices = shrunk_polytopes(ith_piece).vertices;
    assert(abs(polyarea(theseVertices(:,1),theseVertices(:,2)) - 6)<1E-10);
end

% Two holes, of which only one joins the outline by the cut: every piece
% has the holes field, and the piece keeps the other hole
test_polytope = struct('vertices',[0 0; 12 0; 12 6; 0 6; 0 0], ...
    'holes',{{[3 1; 2 2; 3 3; 4 2; 3 1], [7 2; 7 4; 9 4; 9 2; 7 2]}});
shrunk_polytopes = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 0.5);
assert(isscalar(shrunk_polytopes));
assert(isscalar(shrunk_polytopes(1).holes));
assert(max(abs(shrunk_polytopes(1).holes{1} - [6.5 1.5; 6.5 4.5; 9.5 4.5; 9.5 1.5; 6.5 1.5]),[],'all')<1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A negative cut is an error
figNum = 20009;
titleString = sprintf('TEST case: A negative cut is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

test_polytope = struct('vertices',[0 0; 1 0; 1 1; 0 1; 0 0]*5);
flag_errored = false;
try
    fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, -0.1);
catch ME
    flag_errored = true;
    assert(contains(ME.message,'zero or more'));
end
assert(flag_errored);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Separate pieces: a point kept from an earlier depth, and the holes field
% Worked out by hand (VertexSkeleton W014). The skeleton is found for
% several separate pieces and given to the function.
% * A 4 x 4 square and a separate 1 x 1 square: the small one becomes its
%   % center (10.5, 0.5) at a cut of 0.5, the large one its center (2, 2)
%   % at a cut of 2. Cut by 2.5 with KeepCollapsed=1, both points are kept:
%   % the small one from an earlier depth, the large one from this depth.
% * A 10 x 10 square with a 4 x 4 hole (a ring), and a separate 1 x 1
%   % square at x = 20, cut by 0.25: the ring keeps its hole, and the square
%   % gets an empty holes field, as every piece does once one has holes.
figNum = 20010;
titleString = sprintf('TEST case: Separate pieces: a point kept from an earlier depth, and the holes field');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Two separate squares
twoSquares = {[0 0; 4 0; 4 4; 0 4; 0 0], [10 0; 11 0; 11 1; 10 1; 10 0]};
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(twoSquares, FigNum=-1);
assert(max(abs(cut_distance - [0; 0.5; 2]))<1E-10);
shrunk_polytopes = fcn_VSkel_polytopeShrinkFromEdges_fast(struct('vertices',twoSquares{1}), 2.5, ...
    CutDistance=cut_distance, VertexSkeleton=vertexSkeleton, KeepCollapsed=1);
assert(length(shrunk_polytopes)==2);
keptPoints = sortrows([shrunk_polytopes(1).vertices(1,:); shrunk_polytopes(2).vertices(1,:)]);
assert(max(abs(keptPoints - [2 2; 10.5 0.5]),[],'all')<1E-10);
assert(all(arrayfun(@(onePiece) size(onePiece.vertices,1), shrunk_polytopes)==2));

% A ring and a separate square
ringAndSquare = {[0 0; 10 0; 10 10; 0 10; 0 0], [3 3; 3 7; 7 7; 7 3; 3 3], [20 0; 21 0; 21 1; 20 1; 20 0]};
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(ringAndSquare, FigNum=-1);
shrunk_polytopes = fcn_VSkel_polytopeShrinkFromEdges_fast(struct('vertices',ringAndSquare{1}), 0.25, ...
    CutDistance=cut_distance, VertexSkeleton=vertexSkeleton);
assert(length(shrunk_polytopes)==2);
Nholes = arrayfun(@(onePiece) numel(onePiece.holes), shrunk_polytopes);
assert(isequal(sort(Nholes), [0 1]));
squarePiece = shrunk_polytopes(Nholes==0);
assert(isequal(squarePiece.holes, cell(1,0)));
assert(max(abs(squarePiece.vertices - [20.25 0.25; 20.75 0.25; 20.75 0.75; 20.25 0.75; 20.25 0.25]),[],'all')<1E-10);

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

test_polytope.vertices = [0 0; 1 0; 1 1; 0 1; 0 0]*5;
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);

shrunk_polytopes = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 0.1, FigNum=[]);

assert(max(abs(shrunk_polytopes.vertices - [0.1 0.1; 4.9 0.1; 4.9 4.9; 0.1 4.9; 0.1 0.1]),[],'all') < 1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

test_polytope.vertices = [0 0; 1 0; 1 1; 0 1; 0 0]*5;
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);

shrunk_polytopes = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 0.1, FigNum=-1);

assert(max(abs(shrunk_polytopes.vertices - [0.1 0.1; 4.9 0.1; 4.9 4.9; 0.1 4.9; 0.1 0.1]),[],'all') < 1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of the full version and this fast variant
% Both reuse the skeleton, so only the shrinking itself is timed
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 100;
vertices = [5 4; 6 0; 10 0; 10 10; 6 10; 5 6; 4 10; 0 10; 0 0; 4 0; 5 4];
test_polytope = struct('vertices',vertices);
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope, 1);
[~, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 0.5);

% The full version, fast mode, reusing the skeleton
tic;
for ith_test = 1:Niterations
    fcn_VSkel_polytopeShrinkFromEdges(test_polytope, 0.5, cut_distance, vertexSkeleton, -1);
end
slow_method = toc;

% This fast variant, reusing the skeleton
tic;
for ith_test = 1:Niterations
    fcn_VSkel_polytopeShrinkFromEdges_fast(test_polytope, 0.5, cut_distance, vertexSkeleton, -1);
end
fast_method = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% Plot results as bar chart
figure(373737);
clf;
hold on;
barLabels = {'Full version (fig_num=-1)','Fast variant'};
X = categorical(barLabels);
X = reordercats(X,barLabels); % Forces bars to appear in this exact order, not alphabetized
Y = [slow_method fast_method]*1000/Niterations;
bar(X,Y)
ylabel('Execution time (Milliseconds)')
fprintf(1,'Average time per call (ms): full version %.3f, fast variant %.3f\n',Y(1),Y(2));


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

    %% Fails because edge_cut is negative
    fcn_VSkel_polytopeShrinkFromEdges_fast(struct('vertices',[0 0; 1 0; 1 1; 0 1; 0 0]), -1);

    %% Fails because the polytope has no vertices field
    fcn_VSkel_polytopeShrinkFromEdges_fast(struct('points',[0 0; 1 0; 1 1; 0 1; 0 0]), 0.1);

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
