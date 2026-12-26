% script_test_fcn_VSkel_openSpaceSkeleton.m
% tests fcn_VSkel_openSpaceSkeleton.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write (VertexSkeleton Q189 A, W035)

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

%% DEMO case: A shape with a notch, grown until the notch is gone
figNum = 10001;
titleString = sprintf('DEMO case: A shape with a notch, grown until the notch is gone');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The shape: 5 x 3, with a notch 1 wide and 2 deep in its top
vertices = [0 0; 5 0; 5 3; 3 3; 3 1; 2 1; 2 3; 0 3; 0 0];

% The call, exactly as you would type it:
%   vertices  - the shape, found above
%   MaxGrowth - how far it must be able to grow
%   FigNum    - the figure to plot its growth in
storedGrowth = fcn_VSkel_openSpaceSkeleton(vertices, MaxGrowth=2, FigNum=figNum);

% The shape grown by 0.7, read from the result
grownPoints = fcn_VSkel_shapeAtCut(storedGrowth, 0.7);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types and sizes
assert(isstruct(storedGrowth));
assert(all(isfield(storedGrowth, {'Cuts','Base','Direction','GrowthLimit'})));
assert(numel(storedGrowth.Base)==numel(storedGrowth.Cuts) && numel(storedGrowth.Direction)==numel(storedGrowth.Cuts));

% Check variable values. By hand: the notch closes at 0.5, and is the only
% event; from then on the shape is a rectangle, 6.4 x 4.4 at a growth of 0.7
assert(max(abs(storedGrowth.Cuts - [0; 0.5])) < 1E-10);
assert(storedGrowth.GrowthLimit >= 2);
assert(abs(fcn_INTERNAL_outlineArea(grownPoints) - 6.4*4.4) < 1E-9);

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

%% TEST case: Worked by hand: a square, a hole, an island, two shapes
figNum = 20001;
titleString = sprintf('TEST case: Worked by hand: a square, a hole, an island, two shapes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A 2 x 2 square never has an event: (2 + 2g) on a side
storedGrowth = fcn_VSkel_openSpaceSkeleton([0 0; 2 0; 2 2; 0 2; 0 0], FigNum=-1);
assert(isequal(storedGrowth.Cuts, 0));
assert(abs(fcn_INTERNAL_outlineArea(fcn_VSkel_shapeAtCut(storedGrowth, 1.5)) - 25) < 1E-9);

% A 10 x 10 square with a 6 x 6 hole: the hole shrinks and is gone at 3
squareWithHole = {[0 0; 10 0; 10 10; 0 10; 0 0], [2 2; 2 8; 8 8; 8 2; 2 2]};
storedGrowth = fcn_VSkel_openSpaceSkeleton(squareWithHole, FigNum=-1);
assert(max(abs(storedGrowth.Cuts - [0; 3])) < 1E-10);
assert(abs(fcn_INTERNAL_outlineArea(fcn_VSkel_shapeAtCut(storedGrowth, 1)) - (12^2 - 4^2)) < 1E-9);
assert(abs(fcn_INTERNAL_outlineArea(fcn_VSkel_shapeAtCut(storedGrowth, 4)) - 18^2) < 1E-9);

% The same with a 2 x 2 island in the middle of the hole: the ring of open
% space, 2 wide, closes at 1
storedGrowth = fcn_VSkel_openSpaceSkeleton([squareWithHole, {[4 4; 6 4; 6 6; 4 6; 4 4]}], FigNum=-1);
assert(abs(fcn_INTERNAL_outlineArea(fcn_VSkel_shapeAtCut(storedGrowth, 0.5)) - (11^2 - 5^2 + 3^2)) < 1E-9);
assert(abs(fcn_INTERNAL_outlineArea(fcn_VSkel_shapeAtCut(storedGrowth, 1.5)) - 13^2) < 1E-9);

% Two 2 x 2 squares 1 apart: they join at 0.5 into a 6 x 3 rectangle
storedGrowth = fcn_VSkel_openSpaceSkeleton({[0 0; 2 0; 2 2; 0 2; 0 0], [3 0; 5 0; 5 2; 3 2; 3 0]}, FigNum=-1);
assert(abs(fcn_INTERNAL_outlineArea(fcn_VSkel_shapeAtCut(storedGrowth, 0.4)) - 2*2.8^2) < 1E-9);
assert(abs(fcn_INTERNAL_outlineArea(fcn_VSkel_shapeAtCut(storedGrowth, 0.6)) - 6.2*3.2) < 1E-9);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Detailed shapes against polybuffer
figNum = 20002;
titleString = sprintf('TEST case: Detailed shapes against polybuffer');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% polybuffer grows a shape with sharp corners too. It is applied in 50 small
% steps (one large step can go wrong where parts meet), at a size of 1000
for shapeName = {'drawn horse','drawn tree','drawn dog','ring','U'}
    loops = fcn_VSkel_loadTestShape(shapeName{1}, FigNum=-1);
    allPoints = vertcat(loops{:});
    scaleUp = 1000/max(max(allPoints) - min(allPoints));
    loops = cellfun(@(thisLoop) thisLoop*scaleUp, loops, 'UniformOutput', false);
    storedGrowth = fcn_VSkel_openSpaceSkeleton(loops, FigNum=-1);
    startShape = fcn_INTERNAL_outlineShape(storedGrowth.Base{1});
    for growth = [15 60 300]
        stepShape = startShape;
        for ith_step = 1:50
            stepShape = polybuffer(stepShape, growth/50, 'JointType','miter','MiterLimit',1000);
        end
        grownArea = fcn_INTERNAL_outlineArea(fcn_VSkel_shapeAtCut(storedGrowth, growth));
        assert(abs(grownArea - area(stepShape)) < 1E-6*grownArea, '%s grown by %g: %.6f, polybuffer %.6f', shapeName{1}, growth, grownArea, area(stepShape));
    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The grown shape settles, whatever the box
figNum = 20003;
titleString = sprintf('TEST case: The grown shape settles, whatever the box');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The horse, 3 long, has its last event at a growth of about 22 (measured
% with boxes from 600 to 60000): a larger box adds none
loops = fcn_VSkel_loadTestShape('drawn horse', FigNum=-1);
theseVertices = loops{1}*3/max(max(loops{1}) - min(loops{1}));
storedNear = fcn_VSkel_openSpaceSkeleton(theseVertices, MaxGrowth=40, FigNum=-1);
storedFar  = fcn_VSkel_openSpaceSkeleton(theseVertices, MaxGrowth=400, FigNum=-1);
assert(numel(storedNear.Cuts)==numel(storedFar.Cuts));
assert(max(abs(storedNear.Cuts - storedFar.Cuts)) < 1E-5);
assert(storedFar.Cuts(end) < 25);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Wrong inputs are errors
figNum = 20004;
titleString = sprintf('TEST case: Wrong inputs are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

for badGrowth = {0, -1, Inf, [1 2]}
    errorID = '';
    try
        fcn_VSkel_openSpaceSkeleton([0 0; 2 0; 2 2; 0 2; 0 0], MaxGrowth=badGrowth{1});
    catch errorInfo
        errorID = errorInfo.identifier;
    end
    assert(strcmp(errorID, 'VSkel:openSpaceBadMaxGrowth'));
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

%% Normal mode without a figure and fast mode give the same
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=[] and FigNum=-1\n',figNum);
figure(figNum); close(figNum);

vertices = [0 0; 5 0; 5 3; 3 3; 3 1; 2 1; 2 3; 0 3; 0 0];
assert(isequaln(fcn_VSkel_openSpaceSkeleton(vertices, FigNum=[]), fcn_VSkel_openSpaceSkeleton(vertices, FigNum=-1)));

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

    %% Fails because MaxGrowth is not above 0
    fcn_VSkel_openSpaceSkeleton([0 0; 2 0; 2 2; 0 2; 0 0], MaxGrowth=0);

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

%% fcn_INTERNAL_outlineArea
function totalArea = fcn_INTERNAL_outlineArea(outlinePoints)
% The area an outline encloses: the signed areas of its loops added up
% (holes and pockets run clockwise, so they count below 0)
totalArea = 0;
loopBreaks = [0; find(isnan(outlinePoints(:,1)))];
for ith_loop = 1:numel(loopBreaks)-1
    thisLoop = outlinePoints(loopBreaks(ith_loop)+1:loopBreaks(ith_loop+1)-1,:);
    totalArea = totalArea + 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
end
end % Ends fcn_INTERNAL_outlineArea

%% fcn_INTERNAL_outlineShape
function shape = fcn_INTERNAL_outlineShape(outlinePoints)
% An outline as a polyshape: outer loops joined, holes taken away
shape = polyshape();
loopBreaks = [0; find(isnan(outlinePoints(:,1)))];
for flagHoles = [false true]
    for ith_loop = 1:numel(loopBreaks)-1
        thisLoop = outlinePoints(loopBreaks(ith_loop)+1:loopBreaks(ith_loop+1)-1,:);
        signedArea = 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
        if flagHoles && signedArea<0
            shape = subtract(shape, polyshape(thisLoop(1:end-1,:)));
        elseif ~flagHoles && signedArea>0
            shape = union(shape, polyshape(thisLoop(1:end-1,:)));
        end
    end
end
end % Ends fcn_INTERNAL_outlineShape
