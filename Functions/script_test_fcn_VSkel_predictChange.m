% script_test_fcn_VSkel_predictChange.m
% tests fcn_VSkel_predictChange.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write (VertexSkeleton W061, D085)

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

%% DEMO case: One corner of a long map moves; where can the skeleton change?
figNum = 10001;
titleString = sprintf('DEMO case: One corner of a long map moves; where can the skeleton change?');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The shape before the edit, and after: its 30th corner moves by half a metre
loopsBefore = fcn_VSkel_loadTestShape('rooms and hallways', Seed=1, NumRooms=6);
loopsAfter = loopsBefore;
loopsAfter{1}(30,:) = loopsAfter{1}(30,:) + [0.3 -0.4];

% The points to ask about: a grid over the map
[x, y] = meshgrid(0:0.25:90, -9:0.25:9);
isInside = inpolygon(x, y, loopsBefore{1}(:,1), loopsBefore{1}(:,2));
points = [x(isInside) y(isInside)];

% The call, exactly as you would type it:
%   loopsBefore, loopsAfter - the shape before and after the edit
%   points                  - the points to ask about
%   FigNum                  - the figure to plot the answer in
canChange = fcn_VSkel_predictChange(loopsBefore, loopsAfter, points, FigNum=figNum);

% For automatic testing only: check the results
assert(islogical(canChange) && numel(canChange)==size(points,1));
assert(any(canChange) && mean(canChange) < 0.25); % most of the map stays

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

%% TEST case: No edit, and a rectangle worked by hand
figNum = 20001;
titleString = sprintf('TEST case: No edit, and a rectangle worked by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% No edit: nothing can change
before = [0 0; 9 0; 9 3; 0 3; 0 0];
points = [0.5 1.5; 4 0.2; 4 2.8; 8.9 1.5; 4 1.4];
assert(~any(fcn_VSkel_predictChange(before, before, points)));

% The right wall moves out by 1. The left wall, and it alone, keeps its strip:
% the long walls got longer, so what they sweep can change
after = [0 0; 10 0; 10 3; 0 3; 0 0];
[canChange, changedWalls] = fcn_VSkel_predictChange(before, after, points);
assert(isequal(canChange, logical([0;1;1;1;1])));
assert(size(changedWalls,1)==3);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Where no change is predicted, both skeletons are the same
figNum = 20002;
titleString = sprintf('TEST case: Where no change is predicted, both skeletons are the same');
fprintf(1,'Figure %.0f: %s (about 10 s)\n',figNum, titleString);
figure(figNum); close(figNum);

% Random edits of random shapes: a corner moved by 1 to 15% of the size.
% Points all along both skeletons, found by the library: each one where no
% change is predicted must lie on the other skeleton too
randomStream = RandStream('mt19937ar','Seed',5);
kinds = {'rooms and hallways','drawn horse','random bush','random star','showcase warehouse','random convex'};
Nedits = 0;
Nkept = 0;
warningState = warning('off','all');
while Nedits < 90
    loopsBefore = fcn_VSkel_loadTestShape(kinds{1+mod(Nedits,numel(kinds))}, Seed=1+floor(Nedits/6), NumRooms=4);
    loopsAfter = loopsBefore;
    ith_loop = randi(randomStream, numel(loopsBefore));
    ith_corner = randi(randomStream, size(loopsBefore{ith_loop},1)-1);
    allPoints = vertcat(loopsBefore{:});
    shapeSize = max(max(allPoints) - min(allPoints));
    angle = 2*pi*rand(randomStream);
    loopsAfter{ith_loop}(ith_corner,:) = loopsAfter{ith_loop}(ith_corner,:) + shapeSize*0.15^(1+rand(randomStream))*[cos(angle) sin(angle)];
    loopsAfter{ith_loop}(end,:) = loopsAfter{ith_loop}(1,:);
    if ~fcn_INTERNAL_isSimple(loopsAfter)
        continue % the edit made the outline cross itself
    end
    pathsBefore = fcn_INTERNAL_libraryPaths(loopsBefore);
    pathsAfter  = fcn_INTERNAL_libraryPaths(loopsAfter);
    for pathPair = {pathsBefore pathsAfter; pathsAfter pathsBefore}'
        points = fcn_INTERNAL_pointsAlong(pathPair{1});
        isKept = ~fcn_VSkel_predictChange(loopsBefore, loopsAfter, points);
        distance = fcn_INTERNAL_distanceToPaths(points(isKept,:), pathPair{2});
        assert(all(distance < 1E-7*shapeSize), 'edit %d: the skeleton changed where no change was predicted', Nedits+1);
        Nkept = Nkept + nnz(isKept);
    end
    Nedits = Nedits + 1;
end
warning(warningState);
fprintf(1,'Edits: %d; points where no change was predicted, and none was found: %d\n', Nedits, Nkept);
assert(Nkept > 5000);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Wrong points are an error
figNum = 20003;
titleString = sprintf('TEST case: Wrong points are an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

errorFound = '';
try
    fcn_VSkel_predictChange([0 0; 1 0; 0 1; 0 0], [0 0; 1 0; 0 1; 0 0], [1 1 1]);
catch errorInfo
    errorFound = errorInfo.identifier;
end
assert(strcmp(errorFound,'VSkel:badInput'));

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

before = [0 0; 9 0; 9 3; 0 3; 0 0];
after = [0 0; 10 0; 10 3; 0 3; 0 0];
assert(fcn_VSkel_predictChange(before, after, [8 1.5], FigNum=[]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

before = [0 0; 9 0; 9 3; 0 3; 0 0];
after = [0 0; 10 0; 10 3; 0 3; 0 0];
assert(isequal(fcn_VSkel_predictChange(before, after, [8 1.5; 0.2 1.5], FigNum=-1), logical([1;0])));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum); close(figNum);

Niterations = 20;
before = [0 0; 9 0; 9 3; 0 3; 0 0];
after = [0 0; 10 0; 10 3; 0 3; 0 0];
tic;
for ith_test = 1:Niterations
    fcn_VSkel_predictChange(before, after, [8 1.5], FigNum=[]);
end
slow_method = toc;
tic;
for ith_test = 1:Niterations
    fcn_VSkel_predictChange(before, after, [8 1.5], FigNum=-1);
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

    %% Fails because the points have three columns
    fcn_VSkel_predictChange([0 0; 1 0; 0 1; 0 0], [0 0; 1 0; 0 1; 0 0], [1 1 1]);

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

%% fcn_INTERNAL_isSimple
function isSimple = fcn_INTERNAL_isSimple(loops)
% Does no wall cross or touch another one it does not follow?
starts = zeros(0,2); ends = zeros(0,2);
for ith_loop = 1:numel(loops)
    starts = [starts; loops{ith_loop}(1:end-1,:)]; %#ok<AGROW>
    ends   = [ends; loops{ith_loop}(2:end,:)]; %#ok<AGROW>
end
isSimple = true;
for ith_wall = 1:size(starts,1)
    d1 = ends(ith_wall,:) - starts(ith_wall,:);
    d2 = ends - starts;
    gap = starts - starts(ith_wall,:);
    crossed = d1(1)*d2(:,2) - d1(2)*d2(:,1);
    t = (gap(:,1).*d2(:,2) - gap(:,2).*d2(:,1))./crossed;
    u = (gap(:,1)*d1(2) - gap(:,2)*d1(1))./crossed;
    isNext = all(starts==ends(ith_wall,:),2) | all(ends==starts(ith_wall,:),2);
    isSimple = isSimple && ~any(t>-0.01 & t<1.01 & u>-0.01 & u<1.01 & ~isNext);
end
end % Ends fcn_INTERNAL_isSimple

%% fcn_INTERNAL_libraryPaths
function rows = fcn_INTERNAL_libraryPaths(loops)
% The library's skeleton as rows of [x1 y1 x2 y2], without the points it
% keeps in the middle of a straight wall after a split
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
rows = zeros(0,4);
for ith_depth = 1:numel(cut_distance)-1
    thisStep = cut_distance(ith_depth+1) - cut_distance(ith_depth);
    for ith_polytope = 1:numel(vertexSkeleton(ith_depth).polytope)
        thisPolytope = vertexSkeleton(ith_depth).polytope(ith_polytope);
        vertices = thisPolytope.Vertices;
        moves = thisPolytope.vector_direction_of_unit_cut;
        faces = thisPolytope.Faces;
        middles = vertices + 0.5*thisStep*moves;
        keep = vecnorm(moves,2,2)>0;
        for ith_vertex = 1:size(vertices,1)*(size(vertices,1)>2)
            before = faces(faces(:,2)==ith_vertex,1);
            after  = faces(faces(:,1)==ith_vertex,2);
            if isscalar(before) && isscalar(after)
                stepIn  = middles(ith_vertex,:) - middles(before,:);
                stepOut = middles(after,:) - middles(ith_vertex,:);
                keep(ith_vertex) = keep(ith_vertex) && ~(abs(stepIn(1)*stepOut(2) - stepIn(2)*stepOut(1)) < 1E-9*norm(stepIn)*norm(stepOut) && stepIn*stepOut' > 0);
            end
        end
        rows = [rows; vertices(keep,:) vertices(keep,:)+thisStep*moves(keep,:)]; %#ok<AGROW>
    end
end
end % Ends fcn_INTERNAL_libraryPaths

%% fcn_INTERNAL_pointsAlong
function points = fcn_INTERNAL_pointsAlong(paths)
% Points along every path
points = zeros(0,2);
for share = [0.05 0.35 0.65 0.95]
    points = [points; paths(:,1:2) + share*(paths(:,3:4) - paths(:,1:2))]; %#ok<AGROW>
end
end % Ends fcn_INTERNAL_pointsAlong

%% fcn_INTERNAL_distanceToPaths
function distance = fcn_INTERNAL_distanceToPaths(points, paths)
% How far each point is from the nearest of these paths
distance = inf(size(points,1),1);
for ith_path = 1:size(paths,1)
    thisStep = paths(ith_path,3:4) - paths(ith_path,1:2);
    share = (points - paths(ith_path,1:2))*thisStep'/max(thisStep*thisStep',realmin);
    share = max(0,min(1,share));
    distance = min(distance, vecnorm(points - paths(ith_path,1:2) - share.*thisStep,2,2));
end
end % Ends fcn_INTERNAL_distanceToPaths
