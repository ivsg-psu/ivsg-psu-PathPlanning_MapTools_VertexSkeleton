% script_test_fcn_VSkel_polytopeFirstOutwardCut.m
% tests fcn_VSkel_polytopeFirstOutwardCut.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the code (VertexSkeleton W020, D041)

% TO-DO:
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: A U-shape whose slot closes as it grows
figNum = 10001;
titleString = sprintf('DEMO case: A U-shape whose slot closes as it grows');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% A 3 x 3 U-shape with a slot 1 wide and 2 deep. Grown outward, the slot's
% side walls move toward each other, so its bottom wall (1 long) shrinks
% to nothing at a cut of -0.5.
vertices = [0 0; 3 0; 3 3; 2 3; 2 1; 1 1; 1 3; 0 3; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);

% The call, exactly as you would type it:
%   vertexSkeleton - the skeleton found above (only its first depth is used)
%   FigNum         - the figure to plot into (leave it out for no plot)
firstOutwardCut = fcn_VSkel_polytopeFirstOutwardCut(vertexSkeleton, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types and sizes
assert(isnumeric(firstOutwardCut) && isscalar(firstOutwardCut));

% Check variable values
assert(abs(firstOutwardCut - (-0.5)) < 1E-12);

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

%% TEST case: Shapes with no outward event
figNum = 20001;
titleString = sprintf('TEST case: Shapes with no outward event');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A square (convex) never has one
[~, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 2 0; 2 2; 0 2; 0 0], FigNum=-1);
assert(isinf(fcn_VSkel_polytopeFirstOutwardCut(vertexSkeleton)) && fcn_VSkel_polytopeFirstOutwardCut(vertexSkeleton) < 0);

% Nor does an L-shape: its one inward corner moves out diagonally, and the
% walls beside it keep their length
[~, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 4 0; 4 1.5; 1.5 1.5; 1.5 3; 0 3; 0 0], FigNum=-1);
assert(isinf(fcn_VSkel_polytopeFirstOutwardCut(vertexSkeleton)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Up to the first outward event, the rule matches polybuffer
figNum = 20002;
titleString = sprintf('TEST case: Up to the first outward event, the rule matches polybuffer');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The U-shape grown by 0.4 (before its event at -0.5) by the rule has the
% same area as polybuffer's outward offset with mitered corners
vertices = [0 0; 3 0; 3 3; 2 3; 2 1; 1 1; 1 3; 0 3; 0 0];
[~, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);
firstPiece = vertexSkeleton(1).polytope(1);
grownLoops = fcn_VSkel_polytopeLoopsFromFaces(firstPiece.Vertices - 0.4*firstPiece.vector_direction_of_unit_cut, firstPiece.Faces);
grownLoop = grownLoops{1};
ruleArea = 0.5*sum(grownLoop(1:end-1,1).*grownLoop(2:end,2) - grownLoop(2:end,1).*grownLoop(1:end-1,2));
bufferArea = area(polybuffer(polyshape(vertices(1:end-1,:)), 0.4, 'JointType', 'miter', 'MiterLimit', 1000));
assert(abs(ruleArea - bufferArea) < 1E-9);

% The library's floor plan: its first outward event is near -1.387 m
% (measured 2026-12-15, D041)
loops = fcn_VSkel_loadTestShape('showcase floor plan');
[~, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
assert(abs(fcn_VSkel_polytopeFirstOutwardCut(vertexSkeleton) - (-1.3874)) < 1E-3);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A wrong skeleton is an error
figNum = 20003;
titleString = sprintf('TEST case: A wrong skeleton is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

flag_errored = false;
try
    fcn_VSkel_polytopeFirstOutwardCut(struct('polytope', struct('Vertices', [0 0; 1 0; 0 1])));
catch ME
    flag_errored = true;
    assert(strcmp(ME.identifier, 'VSkel:firstOutwardCut:badSkeleton'));
end
assert(flag_errored);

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

vertexSkeleton = fcn_INTERNAL_uShapeSkeleton();

firstOutwardCut = fcn_VSkel_polytopeFirstOutwardCut(vertexSkeleton, FigNum=[]);
assert(abs(firstOutwardCut - (-0.5)) < 1E-12);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

vertexSkeleton = fcn_INTERNAL_uShapeSkeleton();

firstOutwardCut = fcn_VSkel_polytopeFirstOutwardCut(vertexSkeleton, FigNum=-1);
assert(abs(firstOutwardCut - (-0.5)) < 1E-12);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 200;
vertexSkeleton = fcn_INTERNAL_uShapeSkeleton();

tic;
for ith_test = 1:Niterations
    firstOutwardCut = fcn_VSkel_polytopeFirstOutwardCut(vertexSkeleton, FigNum=[]);
end
slow_method = toc;

tic;
for ith_test = 1:Niterations
    firstOutwardCut = fcn_VSkel_polytopeFirstOutwardCut(vertexSkeleton, FigNum=-1);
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

    %% Fails because the skeleton has no Faces or unit-cut vectors
    fcn_VSkel_polytopeFirstOutwardCut(struct('polytope', struct('Vertices', [0 0; 1 0; 0 1])));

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

%% fcn_INTERNAL_uShapeSkeleton
function vertexSkeleton = fcn_INTERNAL_uShapeSkeleton()
% The skeleton of the DEMO case's U-shape (a 3 x 3 square with a slot 1
% wide and 2 deep), whose first outward event is at a cut of -0.5
vertices = [0 0; 3 0; 3 3; 2 3; 2 1; 1 1; 1 3; 0 3; 0 0];
[~, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);
end % Ends fcn_INTERNAL_uShapeSkeleton
