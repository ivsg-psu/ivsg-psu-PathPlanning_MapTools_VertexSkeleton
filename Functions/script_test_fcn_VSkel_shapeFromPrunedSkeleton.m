% script_test_fcn_VSkel_shapeFromPrunedSkeleton.m
% tests fcn_VSkel_shapeFromPrunedSkeleton.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write (VertexSkeleton Q190 A, W035)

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

%% DEMO case: The tree, its skeleton pruned by one level of branches
figNum = 10001;
titleString = sprintf('DEMO case: The tree, its skeleton pruned by one level of branches');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The shape, and its vertex skeleton (FigNum=-1: fast mode, no plot)
loops = fcn_VSkel_loadTestShape('drawn tree');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);

% The call, exactly as you would type it:
%   cut_distance, vertexSkeleton - the skeleton, found above
%   Levels - 1 prunes every branch from a corner to the first junction
%   FigNum - the figure to plot the new shape in
prunedLoops = fcn_VSkel_shapeFromPrunedSkeleton(cut_distance, vertexSkeleton, Levels=1, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results. One closed loop, almost
% the original: less than 0.5% of the area missing, and as much added
assert(iscell(prunedLoops) && isscalar(prunedLoops));
assert(isequal(prunedLoops{1}(1,:), prunedLoops{1}(end,:)));
originalShape = polyshape(loops{1}(1:end-1,:));
newShape = polyshape(prunedLoops{1}(1:end-1,:));
assert(area(subtract(originalShape,newShape)) < 0.005*area(originalShape));
assert(area(subtract(newShape,originalShape)) < 0.005*area(originalShape));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


%% Test cases start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _______        _
%  |__   __|      | |
%     | | ___  ___| |_    ___ __ _ ___  ___  ___
%     | |/ _ \/ __| __|  / __/ _` / __|/ _ \/ __|
%     | |  __/\__ \ |_  | (_| (_| \__ \  __/\__ \
%     |_|\___||___/\__|  \___\__,_|___/\___||___/
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Test%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST cases\n');

%% TEST case: With nothing pruned, the original comes back
figNum = 20001;
titleString = sprintf('TEST case: With nothing pruned, the original comes back');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% (The floor plan has corridors that shrink to lines, whose walls stay half
% a corridor away while the cut goes on)
for shapeName = {'drawn tree','drawn horse','showcase floor plan','single bush','ring','two rooms','warehouse with perimeter pillars'}
    loops = fcn_VSkel_loadTestShape(shapeName{1}, FigNum=-1);
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
    prunedLoops = fcn_VSkel_shapeFromPrunedSkeleton(cut_distance, vertexSkeleton, Levels=0, FigNum=-1);
    originalShape = fcn_INTERNAL_loopsShape(fcn_VSkel_polytopeCleanLoops(loops, FigNum=-1));
    newShape = fcn_INTERNAL_loopsShape(prunedLoops);
    assert(area(xor(originalShape,newShape)) < 1E-6*area(originalShape), 'Shape "%s"', shapeName{1});
    Ncorners = sum(cellfun(@(thisLoop) size(thisLoop,1)-1, prunedLoops));
    assert(Ncorners == size(vertcat(vertexSkeleton(1).polytope.Vertices),1), 'Shape "%s": %.0f corners', shapeName{1}, Ncorners);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Flat ends, worked by hand
figNum = 20002;
titleString = sprintf('TEST case: Flat ends, worked by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A 10 x 4 rectangle: one level removes the four corner branches and leaves
% the middle line from (2,2) to (8,2), 2 from its walls. A flat end 2 out
% from each end of the line gives the rectangle back
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 10 0; 10 4; 0 4; 0 0], FigNum=-1);
prunedLoops = fcn_VSkel_shapeFromPrunedSkeleton(cut_distance, vertexSkeleton, Levels=1);
assert(isequal(size(prunedLoops{1}), [5 2]));
assert(max(abs(sortrows(round(prunedLoops{1}(1:4,:),8)) - [0 0; 0 4; 10 0; 10 4]),[],'all') < 1E-7);

% The same with a pointed right end, from (8,0) and (8,4) to (10,2). The
% first junction there is where the point's branch meets those of (8,0) and
% (8,4): on y = 2, as far from the slanted walls as from the long ones, 2.
% With x its place, (10 - x)/sqrt(2) = 2, so x = 10 - 2*sqrt(2). A flat end
% 2 out from there: the right end is at x = 12 - 2*sqrt(2)
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 8 0; 10 2; 8 4; 0 4; 0 0], FigNum=-1);
prunedLoops = fcn_VSkel_shapeFromPrunedSkeleton(cut_distance, vertexSkeleton, Levels=1);
assert(isequal(size(prunedLoops{1}), [5 2]));
rightEnd = 12 - 2*sqrt(2);
assert(max(abs(sortrows(round(prunedLoops{1}(1:4,:),8)) - [0 0; 0 4; rightEnd 0; rightEnd 4]),[],'all') < 1E-7);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: No spikes, and a hole stays a hole
figNum = 20003;
titleString = sprintf('TEST case: No spikes, and a hole stays a hole');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% No corner of the new shape is far outside the original: a flat end is at
% most sqrt(2) and a little times the clearance out
for shapeName = {'drawn tree','drawn horse','drawn dog','drawn pedestrian','drawn cyclist'}
    loops = fcn_VSkel_loadTestShape(shapeName{1}, FigNum=-1);
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
    shapeSize = max(max(loops{1}) - min(loops{1}));
    for pruneLevels = 1:2
        prunedLoops = fcn_VSkel_shapeFromPrunedSkeleton(cut_distance, vertexSkeleton, Levels=pruneLevels, FigNum=-1);
        newCorners = vertcat(prunedLoops{:});
        assert(all(newCorners >= min(loops{1}) - 0.1*shapeSize & newCorners <= max(loops{1}) + 0.1*shapeSize, 'all'), ...
            'Shape "%s", %.0f levels: a corner is far outside', shapeName{1}, pruneLevels);
    end
end

% The ring keeps the loop round its hole however often it is pruned
loops = fcn_VSkel_loadTestShape('ring', FigNum=-1);
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
prunedLoops = fcn_VSkel_shapeFromPrunedSkeleton(cut_distance, vertexSkeleton, Levels=5, FigNum=-1);
assert(numel(prunedLoops)==2);
assert(abs(area(fcn_INTERNAL_loopsShape(prunedLoops)) - 44) < 1E-6); % 10 x 5, less the 2 x 3 hole

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The graph outputs, and pruning everything away is an error
figNum = 20004;
titleString = sprintf('TEST case: The graph outputs, and pruning everything away is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

loops = fcn_VSkel_loadTestShape('drawn tree', FigNum=-1);
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
[~, nodes, edges, keptEdges] = fcn_VSkel_shapeFromPrunedSkeleton(cut_distance, vertexSkeleton, Levels=1);
[nodesPruned, edgesPruned, keptPruned] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, Levels=1);
assert(isequal(nodes,nodesPruned) && isequal(edges,edgesPruned) && isequal(keptEdges,keptPruned));
% One level leaves no path at any corner of the shape
assert(all(edges(keptEdges,3) > 0));

errorID = '';
try
    fcn_VSkel_shapeFromPrunedSkeleton(cut_distance, vertexSkeleton, Levels=3);
catch errorInfo
    errorID = errorInfo.identifier;
end
assert(strcmp(errorID, 'VSkel:prunedAway'));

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

%% Normal mode without a figure and fast mode give the same
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=[] and FigNum=-1\n',figNum);
figure(figNum); close(figNum);

[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 10 0; 10 4; 0 4; 0 0], FigNum=-1);
assert(isequal(fcn_VSkel_shapeFromPrunedSkeleton(cut_distance, vertexSkeleton, FigNum=[]), ...
    fcn_VSkel_shapeFromPrunedSkeleton(cut_distance, vertexSkeleton, FigNum=-1)));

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

%% BUG
% (none yet)

%% Fail conditions
if 1==0

    %% Fails because nothing is left after pruning a square's four branches
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 2 0; 2 2; 0 2; 0 0], FigNum=-1);
    fcn_VSkel_shapeFromPrunedSkeleton(cut_distance, vertexSkeleton, Levels=1);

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

%% fcn_INTERNAL_loopsShape
function shape = fcn_INTERNAL_loopsShape(loops)
% Closed loops as a polyshape: counter-clockwise loops joined, clockwise
% loops (holes) taken away
shape = polyshape();
signedAreas = cellfun(@(thisLoop) 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2)), loops(:));
for ith_loop = find(signedAreas>0)'
    shape = union(shape, polyshape(loops{ith_loop}(1:end-1,:)));
end
for ith_loop = find(signedAreas<0)'
    shape = subtract(shape, polyshape(loops{ith_loop}(1:end-1,:)));
end
end % Ends fcn_INTERNAL_loopsShape
