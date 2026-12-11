% script_fcn_VSkel_polytopeShrinkFromEdges
% Tests function: fcn_VSkel_polytopeShrinkFromEdges

% REVISION HISTORY:
% 2021_08_02
% -- first written by S. Brennan within MapGen library
% 2025_04_29 by Sean Brennan
% -- updated main script for VSkel library implementation
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- B008, D010, D011: every case moved to the new outputs,
%    [shrunk_polytopes, cut_distance, vertexSkeleton], from the
%    non-convex vertex skeleton. Cuts past the end of the skeleton now
%    return an empty array (or the collapse point, with
%    flag_keepCollapsed). Figures are checked by handle (findall), not gcf.
% -- Added BUG cases 90001-90004: a non-convex shape that splits into two
%    pieces, flag_keepCollapsed, the fast variant, and the old skeleton
%    input being refused.

close all;


%% Demonstration Examples
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  _____                                 _             _   _               ______                           _
% |  __ \                               | |           | | (_)             |  ____|                         | |
% | |  | | ___ _ __ ___   ___  _ __  ___| |_ _ __ __ _| |_ _  ___  _ __   | |__  __  ____ _ _ __ ___  _ __ | | ___  ___
% | |  | |/ _ \ '_ ` _ \ / _ \| '_ \/ __| __| '__/ _` | __| |/ _ \| '_ \  |  __| \ \/ / _` | '_ ` _ \| '_ \| |/ _ \/ __|
% | |__| |  __/ | | | | | (_) | | | \__ \ |_| | | (_| | |_| | (_) | | | | | |____ >  < (_| | | | | | | |_) | |  __/\__ \
% |_____/ \___|_| |_| |_|\___/|_| |_|___/\__|_|  \__,_|\__|_|\___/|_| |_| |______/_/\_\__,_|_| |_| |_| .__/|_|\___||___/
%                                                                                                    | |
%                                                                                                    |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Demonstration%20Examples
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Demonstration case 1: non-normal wall shrinking
fig_num = 9001;
figure(fig_num);
clf;

% this polytope has a vertical wall
vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
% assert that the wall is vertical to start (i.e. x position of 1st and 4th
% vertices are equal)
assert(vertices(1,1) == vertices(4,1));
test_polytope.vertices = vertices;
% fill in other fields from the vertices field
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);


% perform a small edge shrink
edge_cut = 0.1;
[shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, edge_cut, fig_num);

% Check variable types
assert(isstruct(shrunk_polytopes));
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
num_nested = 3; % This is the number of nested figures within the vertex skeleton
assert(length(shrunk_polytopes)==1);
assert(length(vertexSkeleton)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);

% Make sure plot opened up
assert(~isempty(findall(groot,'Type','figure','Number',fig_num)));


% extract new vertices
new_vertices = shrunk_polytopes.vertices;
% assert that new vertices are within 5% error of having the same x
% position
error_tolerance = 0.05;
vertical_error = abs(new_vertices(1,1)-new_vertices(4,1))/new_vertices(4,1);
assert(vertical_error <= error_tolerance,['Wall should be vertical but x positions of start and end point',...
    ' were %d and %d yielding a vertical error of %d. Error tolerance was %d.\n'],...
    new_vertices(1,1),new_vertices(4,1),vertical_error,error_tolerance);

%% failing case 2: concave polytope produced
fig_num = 9002;
figure(fig_num);
clf;

% this polytope is convex
vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
test_polytope.vertices = vertices;
% fill in other fields from the vertices field
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);
% assert that the polytope is convex to start
[angles, ~, ~] = fcn_VSkel_polytopeFindVertexAngles(test_polytope.vertices);
interior_angles = 180-angles*180/pi;
assert(~any(interior_angles>180));
% perform a large edge shrink
edge_cut = 3.6;

[shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges(...
    test_polytope,edge_cut,fig_num);


% Check variable types
assert(isstruct(shrunk_polytopes));
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
num_nested = 3; % This is the number of nested figures within the vertex skeleton
assert(length(shrunk_polytopes)==1);
assert(length(vertexSkeleton)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);

% Make sure plot opened up
assert(~isempty(findall(groot,'Type','figure','Number',fig_num)));

% extract new vertices
new_vertices = shrunk_polytopes.vertices;
% assert that the polytope is convex after shrinking
[new_angles, ~, ~] = fcn_VSkel_polytopeFindVertexAngles(new_vertices);
new_interior_angles = 180-new_angles*180/pi;
assert(~any(new_interior_angles>180),['All interior angles must be < 180 ',...
    'polytope to be convex']);

%% failing case 3: NaN angles produced
% The cut, 4, is larger than the polytope can take (it collapses to a
% point at a cut of about 3.72), so nothing is left: an empty array.
fig_num = 9003;
figure(fig_num);
clf;

% this polytope is convex
vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
test_polytope.vertices = vertices;
% fill in other fields from the vertices field
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);
% assert that the polytope is convex to start
[angles, ~, ~] = fcn_VSkel_polytopeFindVertexAngles(test_polytope.vertices);
interior_angles = 180-angles*180/pi;
assert(~any(interior_angles>180));

% perform an even larger edge shrink - this is larger than the object is
edge_cut = 4;
[shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges(...
    test_polytope,edge_cut,fig_num);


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

% Make sure plot opened up
assert(~isempty(findall(groot,'Type','figure','Number',fig_num)));

%% Repeated cuts
fig_num = 9004;
figure(fig_num);
clf;


vertices = [0 0; 0.4 0.1; 1 1; 0 1; 0 0]*5;
test_polytope.vertices = vertices;

% fill in other fields from the vertices field
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);

step =  0.1;
for edge_cut = step:step:2
    [shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges(...
        test_polytope,edge_cut,fig_num);
end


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

% Make sure plot opened up
assert(~isempty(findall(groot,'Type','figure','Number',fig_num)));

%% Random polytope calculation
fig_num = 9005;
figure(fig_num);
clf;

rng(1);

% Set up polytopes
load('testData_fcn_VSkel_plotPolytopes.mat','polytopes','polytopes2');

% Pick a random polytope
Npolys = length(polytopes);
rand_poly = 1+floor(rand*Npolys);
shrinker = polytopes(rand_poly);

% for edge_cut = edge_cut_step:edge_cut_step:(shrinker.max_radius+edge_cut_step)
edge_cut_step = 0.01;
for edge_cut = edge_cut_step:edge_cut_step:(shrinker.max_radius/1.5+edge_cut_step)
    [shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges(...
        shrinker,edge_cut,fig_num);
end

% Check variable types
assert(isstruct(shrunk_polytopes));
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
num_nested = 5; % This is the number of nested figures within the vertex skeleton
assert(length(vertexSkeleton)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);

% Make sure plot opened up
assert(~isempty(findall(groot,'Type','figure','Number',fig_num)));

%% Basic testing examples
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ____            _        _______        _   _                ______                           _
% |  _ \          (_)      |__   __|      | | (_)              |  ____|                         | |
% | |_) | __ _ ___ _  ___     | | ___  ___| |_ _ _ __   __ _   | |__  __  ____ _ _ __ ___  _ __ | | ___  ___
% |  _ < / _` / __| |/ __|    | |/ _ \/ __| __| | '_ \ / _` |  |  __| \ \/ / _` | '_ ` _ \| '_ \| |/ _ \/ __|
% | |_) | (_| \__ \ | (__     | |  __/\__ \ |_| | | | | (_| |  | |____ >  < (_| | | | | | | |_) | |  __/\__ \
% |____/ \__,_|___/_|\___|    |_|\___||___/\__|_|_| |_|\__, |  |______/_/\_\__,_|_| |_| |_| .__/|_|\___||___/
%                                                       __/ |                             | |
%                                                      |___/                              |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Basic%20Testing%20%20Examples
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Basic example of vertex calculation - a square
fig_num = 1001;
figure(fig_num);
clf;

vertices = [0 0; 1 0; 1 1; 0 1; 0 0]*5;
% vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
test_polytope.vertices = vertices;

% fill in other fields from the vertices field
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);


edge_cut = 0.1;
[shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges( test_polytope,edge_cut,fig_num);

% Check variable types
assert(isstruct(shrunk_polytopes));
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
num_nested = 2; % This is the number of nested figures within the vertex skeleton
assert(length(shrunk_polytopes)==1);
assert(length(vertexSkeleton)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);

% Check values: every edge moved in by 0.1
assert(max(abs(shrunk_polytopes.vertices - [0.1 0.1; 4.9 0.1; 4.9 4.9; 0.1 4.9; 0.1 0.1]),[],'all') < 1E-10);
assert(abs(shrunk_polytopes.area - 4.8^2) < 1E-10);

% Make sure plot opened up
assert(~isempty(findall(groot,'Type','figure','Number',fig_num)));

%% Basic example of vertex calculation - a triangle
fig_num = 1002;
figure(fig_num);
clf;

vertices = [0 0; 1 1; 0 1; 0 0]*5;
test_polytope.vertices = vertices;

% fill in other fields from the vertices field
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);

edge_cut = 0.1;
[shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges(...
    test_polytope,edge_cut,fig_num);

% Check variable types
assert(isstruct(shrunk_polytopes));
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
num_nested = 2; % This is the number of nested figures within the vertex skeleton
assert(length(shrunk_polytopes)==1);
assert(length(vertexSkeleton)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);

% Make sure plot opened up
assert(~isempty(findall(groot,'Type','figure','Number',fig_num)));

%% Basic example of vertex calculation - a triangle with too big a cut
% The triangle collapses to a point at a cut of about 0.293; a cut of 2 is
% past that, so nothing is left: an empty array.
fig_num = 1003;
figure(fig_num);
clf;

vertices = [0 0; 1 1; 0 1; 0 0];
test_polytope.vertices = vertices;

% fill in other fields from the vertices field
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);

edge_cut = 2;
[shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges(...
    test_polytope,edge_cut,fig_num);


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

% Make sure plot opened up
assert(~isempty(findall(groot,'Type','figure','Number',fig_num)));


%% Basic example of vertex calculation - a square, NO FIGURE
fig_num = 1004;
figure(fig_num);
close(fig_num);

vertices = [0 0; 1 0; 1 1; 0 1; 0 0]*5;
% vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
test_polytope.vertices = vertices;

% fill in other fields from the vertices field
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);


edge_cut = 0.1;
[shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges( test_polytope,edge_cut,[]);

% Check variable types
assert(isstruct(shrunk_polytopes));
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
num_nested = 2; % This is the number of nested figures within the vertex skeleton
assert(length(shrunk_polytopes)==1);
assert(length(vertexSkeleton)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);


% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==fig_num));



%% Basic example of vertex calculation - a square, NO FIGURE, FAST MODE
fig_num = 1004;
figure(fig_num);
close(fig_num);

vertices = [0 0; 1 0; 1 1; 0 1; 0 0]*5;
% vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
test_polytope.vertices = vertices;

% fill in other fields from the vertices field
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);


edge_cut = 0.1;
[shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges( test_polytope,edge_cut,-1);

% Check variable types
assert(isstruct(shrunk_polytopes));
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
num_nested = 2; % This is the number of nested figures within the vertex skeleton
assert(length(shrunk_polytopes)==1);
assert(length(vertexSkeleton)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);


% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==fig_num));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
fig_num = 1006;
figure(fig_num);
clf;

figure(fig_num);
axis equal;
hold on;

% Set up polytopes
load('testData_fcn_VSkel_plotPolytopes.mat','polytopes','polytopes2');

% Pick a random polytope
Npolys = length(polytopes);
rand_poly = 1+floor(rand*Npolys);
shrinker = polytopes(rand_poly);

edge_cut = 0.1;
[shrunk_polytopes, cut_distance, vertexSkeleton] = ...
    fcn_VSkel_polytopeShrinkFromEdges(...
        shrinker,edge_cut,fig_num);

edge_cut_step = 0.005;
iterations = (shrinker.max_radius/1.5+edge_cut_step)/edge_cut_step;

% Do calculation without pre-calculation
tic;
% for edge_cut = edge_cut_step:edge_cut_step:(shrinker.max_radius+edge_cut_step)
for edge_cut = edge_cut_step:edge_cut_step:(shrinker.max_radius/1.5+edge_cut_step)
    fcn_VSkel_polytopeShrinkFromEdges(...
        shrinker,edge_cut, -1);
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
% for edge_cut = edge_cut_step:edge_cut_step:(shrinker.max_radius+edge_cut_step)
for edge_cut = edge_cut_step:edge_cut_step:(shrinker.max_radius/1.5+edge_cut_step)
    fcn_VSkel_polytopeShrinkFromEdges(shrinker,edge_cut, cut_distance, vertexSkeleton, -1);
end
fast_method = toc;

% Do calculation with pre-calculation and ONLY vertex calculations,
% FAST_MODE on
tic;
% for edge_cut = edge_cut_step:edge_cut_step:(shrinker.max_radius+edge_cut_step)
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

%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% BUG case 90001: B008, a non-convex shape that splits into two pieces
% Before B008 the function asked fcn_VSkel_polytopeFindVertexSkeleton for
% its old three outputs and errored, and it could only return one polytope.
% This "H" shape has two notches that meet at a cut of about 0.24, so the
% shape splits into a left and a right piece.
fig_num = 90001;
figure(fig_num);
clf;

vertices = [5 4; 6 0; 10 0; 10 10; 6 10; 5 6; 4 10; 0 10; 0 0; 4 0; 5 4];
test_polytope.vertices = vertices;
% The shape is non-convex, so the is_nonconvex flag (1) is given
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope, 1);

edge_cut = 0.5;
[shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, edge_cut, fig_num);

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
h_fig = findall(groot,'Type','figure','Number',fig_num);
assert(~isempty(h_fig));
assert(numel(findall(h_fig,'Type','line')) >= 2);

%% BUG case 90002: B008, flag_keepCollapsed keeps the collapse points
% D011: by default, a cut past the end of the skeleton returns nothing;
% with flag_keepCollapsed = 1 the pieces are kept as the points they
% collapsed to.
fig_num = 90002;
figure(fig_num);
close(fig_num);

vertices = [0 0; 1 0; 1 1; 0 1; 0 0]*5;
test_polytope.vertices = vertices;
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);

% Default: nothing left
shrunk_polytopes = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, 2.6, [], [], 0, -1);
assert(isempty(shrunk_polytopes));

% With the flag: the center point, as a 2-row matrix
shrunk_polytopes = fcn_VSkel_polytopeShrinkFromEdges(test_polytope, 2.6, [], [], 1, -1);
assert(length(shrunk_polytopes)==1);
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
assert(isempty(findall(groot,'Type','figure','Number',fig_num)));

%% BUG case 90003: B008, the fast variant gives the same vertices
fig_num = 90003;
figure(fig_num);
close(fig_num);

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
assert(isempty(findall(groot,'Type','figure','Number',fig_num)));

%% BUG case 90004: B008, the old 2DConvex skeleton input is refused
% D011 (Q017 A): only (cut_distance, vertexSkeleton) is accepted.
fig_num = 90004;
figure(fig_num);
close(fig_num);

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
assert(isempty(findall(groot,'Type','figure','Number',fig_num)));
