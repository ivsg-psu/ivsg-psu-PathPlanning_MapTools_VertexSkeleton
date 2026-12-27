% script_test_fcn_VSkel_animateVertexSkeleton.m
% tests fcn_VSkel_animateVertexSkeleton.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the code (VertexSkeleton W011, D014)
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the skeleton is now given as Vertices, Faces and cut vectors
%   % (VertexSkeleton W010, Q025 A, D016): new TEST case 20006 (the old
%   % closed-loop form is an error that says so) and a fail condition for
%   % it
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST case 20007: a piece with a hole is filled with the hole left
%   % open (VertexSkeleton W010 part 2)

% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - added TEST case 20008: a shape with many events still takes about
%   % 10 s, its pauses shortened together (Q038 A)
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - colouring by weight (VertexSkeleton W018): new DEMO case 10003 and
%   % TEST cases 20009-20012 (both colour ranges, equal weights, a line
%   % segment's two walls, the error without wallIndex, the usual look
%   % without Weights), and two fail conditions
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - FrameCuts, ShowLeftovers and the label options (VertexSkeleton W020,
%   % D040-D043): TEST cases 20013 and 20014
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST cases for lines no test ran (coverage, VertexSkeleton W014):
%   % 20015 (wrong inputs and options are errors), 20016 (a GIF with labels
%   % gets more colours) and 20017 (a weighted piece with a hole is filled
%   % with the hole left open)
%
% 2026_12_16 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TEST cases that build the weighted rectangle run it through the new
%   % fcn_INTERNAL_quiet, so its expected head-on squeeze warning is not
%   % printed (VertexSkeleton W044); checks unchanged. DEMO case 10003
%   % still prints its one warning, and says so
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - DEMO case 10003 no longer prints that expected warning (Q144 C)
% - 20013: no warning past the first outward event, except for a weighted
%   % skeleton; new 20018, a shape grown past its outward events
%   % (VertexSkeleton W070)
% - new TEST case 20019: a merged wall is coloured by its merged weight
%   % (VertexSkeleton W071)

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

%% DEMO case: Two rooms joined by a neck
figNum = 10001;
titleString = sprintf('DEMO case: Two rooms joined by a neck');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The shape: its corners in order, counter-clockwise, with the first corner
% repeated at the end. The neck closes first, then each room shrinks to a
% point.
vertices = [0 0; 4 0; 4 1.5; 8 1.5; 8 0; 12 0; 12 4; 8 4; 8 2.5; 4 2.5; 4 4; 0 4; 0 0];

% Find its vertex skeleton (-1: fast mode, no plot)
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, -1);

% For automatic testing only: save the GIF in a temporary folder
gifFile = fullfile(tempdir,'VSkel_demo_twoRooms.gif');

% The call, exactly as you would type it:
%   cut_distance   - where the skeleton changes, found above
%   vertexSkeleton - the skeleton, found above
%   GifFile        - the file to save the animation in
%   FigNum         - the figure to draw the frames in (omit it to draw them hidden)
[frameCuts, frameDelays] = fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, GifFile=gifFile, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types and sizes
assert(isnumeric(frameCuts));
assert(isnumeric(frameDelays));
assert(isequal(size(frameCuts),size(frameDelays)));

% Check variable values: about 10 s in all, from cut 0 to the last cut
assert(abs(sum(frameDelays)-10)<1E-10);
assert(frameCuts(1)==0);
assert(abs(frameCuts(end)-cut_distance(end))<1E-10);

% The GIF has one image per frame
assert(isfile(gifFile));
gifInfo = imfinfo(gifFile);
assert(length(gifInfo)==length(frameCuts));

% Make sure plot opened up: this case's figure has axes in it. (Do not
% check gcf: in hidden runs MATLAB can make an earlier figure current.)
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: A shape that never splits, without the skeleton lines
figNum = 10002;
titleString = sprintf('DEMO case: A shape that never splits, without the skeleton lines');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The shape: a convex six-sided shape, first corner repeated at the end
vertices = [0 0; 10 0; 5 15; 4 17; 1 13; 0 5; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, -1);

% For automatic testing only: save the GIF in a temporary folder
gifFile = fullfile(tempdir,'VSkel_demo_sixSides.gif');

% The call, exactly as you would type it:
%   cut_distance, vertexSkeleton - the skeleton, found above
%   GifFile      - the file to save the animation in
%   ShowSkeleton - false leaves out the paths of the vertices
%   FigNum       - the figure to draw the frames in
[frameCuts, frameDelays] = fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, GifFile=gifFile, ShowSkeleton=false, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(abs(sum(frameDelays)-10)<1E-10);
assert(length(imfinfo(gifFile))==length(frameCuts));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: A weighted skeleton, coloured by wall weight
figNum = 10003;
titleString = sprintf('DEMO case: A weighted skeleton, coloured by wall weight');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The shape: two rooms joined by a corridor, counter-clockwise, first
% corner repeated at the end. Edge 3, from (4,1.5) to (8,1.5), is the
% corridor's bottom wall.
vertices = [0 0; 4 0; 4 1.5; 8 1.5; 8 0; 12 0; 12 4; 8 4; 8 2.5; 4 2.5; 4 4; 0 4; 0 0];

% One weight per edge: the corridor's bottom wall moves in 3 times as fast
weights = ones(12,1);
weights(3) = 3;

% Find its weighted skeleton (-1: fast mode, no plot). Typed by hand, it prints one
% warning, on purpose: the corridor's two walls (weights 3 and 1) meet
% head-on, a case no source settles, so the run is marked uncertain.
warningState = warning('off','VSkel:weightedUnequalSqueeze'); % For automatic testing only: do not print the expected warning
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton(vertices, Weights=weights, FigNum=-1);
warning(warningState); % For automatic testing only: warnings as they were

% For automatic testing only: save the GIF in a temporary folder
gifFile = fullfile(tempdir,'VSkel_demo_weightedTwoRooms.gif');

% The call, exactly as you would type it:
%   cut_distance, vertexSkeleton - the weighted skeleton, found above
%   GifFile      - the file to save the animation in
%   Weights      - the same weights, to colour the walls and paths by
%   WeightColors - 'greenred' (green for low weights, red for high); the
%                  default, 'blues', goes from light to dark blue
%   FigNum       - the figure to draw the frames in
[frameCuts, frameDelays] = fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, GifFile=gifFile, Weights=weights, WeightColors='greenred', FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(abs(sum(frameDelays)-10)<1E-10);
assert(length(imfinfo(gifFile))==length(frameCuts));

% Make sure plot opened up, with a colour bar
assert(~isempty(findobj(figHandle,'Type','axes')));
assert(isscalar(findall(figHandle,'Type','colorbar')));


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

%% TEST case: Long pauses where the number of pieces changes
figNum = 20001;
titleString = sprintf('TEST case: Long pauses where the number of pieces changes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Two rooms and a neck. Events, worked out by hand: at cut 0.5 the neck
% closes (1 piece becomes 3: two rooms and the neck's line); at cut 2 the
% rooms become points (3 pieces become 1); at cut 3 the line becomes a
% point, the end.
vertices = [0 0; 4 0; 4 1.5; 8 1.5; 8 0; 12 0; 12 4; 8 4; 8 2.5; 4 2.5; 4 4; 0 4; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, -1);
[frameCuts, frameDelays] = fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, FigNum=[]);

assert(abs(frameDelays(abs(frameCuts-0.5)<1E-9)-1.5)<1E-10);
assert(abs(frameDelays(abs(frameCuts-2)<1E-9)-1.5)<1E-10);
assert(abs(frameDelays(end)-1)<1E-10); % the end hold
assert(abs(frameCuts(end)-3)<1E-10);
assert(abs(sum(frameDelays)-10)<1E-10);

% Every other frame has the same, shorter, time
otherDelays = frameDelays(abs(frameCuts-0.5)>1E-9 & abs(frameCuts-2)>1E-9);
otherDelays = otherDelays(1:end-1);
assert(max(otherDelays)-min(otherDelays)<1E-12);
assert(otherDelays(1)<0.6);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Short pauses where only the number of branches changes
figNum = 20002;
titleString = sprintf('TEST case: Short pauses where only the number of branches changes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A convex shape stays one piece: 6 corners, then 5, 4, 3, then a point.
% So 3 short pauses, and the end hold where it becomes a point.
vertices = [0 0; 10 0; 5 15; 4 17; 1 13; 0 5; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, -1);
assert(length(cut_distance)==5);
[frameCuts, frameDelays] = fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, FigNum=[]);

for ith_event = 2:4
    assert(abs(frameDelays(abs(frameCuts-cut_distance(ith_event))<1E-9)-0.6)<1E-10);
end
assert(abs(frameDelays(end)-1)<1E-10);
assert(abs(sum(frameDelays)-10)<1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The timing options
figNum = 20003;
titleString = sprintf('TEST case: The timing options');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vertices = [0 0; 4 0; 4 1.5; 8 1.5; 8 0; 12 0; 12 4; 8 4; 8 2.5; 4 2.5; 4 4; 0 4; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, -1);
[frameCuts, frameDelays] = fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, ...
    TotalSeconds=5, LongPause=0.5, EndHold=0.25, Nframes=20, FigNum=[]);

% 21 steady steps 0.15 apart, from 0 to 3. The event at 3 is the last of
% them; the events at 0.5 and 2 fall between steps and add 2 frames
assert(length(frameCuts)==23);
assert(abs(sum(frameDelays)-5)<1E-10);
assert(abs(frameDelays(abs(frameCuts-2)<1E-9)-0.5)<1E-10);
assert(abs(frameDelays(end)-0.25)<1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The GIF keeps each frame's time
figNum = 20004;
titleString = sprintf('TEST case: The GIF keeps each frame''s time');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vertices = [0 0; 4 0; 4 1.5; 8 1.5; 8 0; 12 0; 12 4; 8 4; 8 2.5; 4 2.5; 4 4; 0 4; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, -1);
gifFile = fullfile(tempdir,'VSkel_test_frameTimes.gif');
[~, frameDelays] = fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, GifFile=gifFile, FigNum=[]);

% A GIF stores each time in hundredths of a second
gifInfo = imfinfo(gifFile);
assert(max(abs([gifInfo.DelayTime]'/100 - frameDelays))<=0.005+1E-12);

% The frames were drawn hidden: no figure is left open
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));
assert(isempty(findall(groot,'Type','figure')));

%% TEST case: A shape that splits in several places
figNum = 20005;
titleString = sprintf('TEST case: A shape that splits in several places');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A comb with three teeth: the number of pieces changes at every event but
% the last, so every pause but the last is a long one
vertices = [0 0; 9 0; 9 5; 8 5; 8 2; 5 2; 5 5; 4 5; 4 2; 1 2; 1 5; 0 5; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, -1);
[frameCuts, frameDelays] = fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, FigNum=[]);
for ith_event = 2:length(cut_distance)-1
    assert(abs(frameDelays(abs(frameCuts-cut_distance(ith_event))<1E-9)-1.5)<1E-10);
end
assert(abs(sum(frameDelays)-10)<1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A skeleton in the old closed-loop form is an error
figNum = 20006;
titleString = sprintf('TEST case: A skeleton in the old closed-loop form is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The old form had a lower-case vertices field holding a closed loop; the
% skeleton now gives Vertices, Faces and vector_direction_of_unit_cut
oldSkeleton = struct('polytope',struct('vertices',[0 0; 1 0; 1 1; 0 0], ...
    'vector_direction_of_unit_cut',[1 2.4; -2.4 -1; 1 -1; 1 2.4]));
flag_errored = false;
try
    fcn_VSkel_animateVertexSkeleton(0, oldSkeleton);
catch ME
    flag_errored = true;
    assert(contains(ME.message,'Vertices, Faces and vector_direction_of_unit_cut'));
end
assert(flag_errored);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A piece with a hole is filled with the hole left open
figNum = 20007;
titleString = sprintf('TEST case: A piece with a hole is filled with the hole left open');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The first stage of the ring of the design's section 2 (a 10 x 5
% rectangle with a hole from 4 to 6 in x and 1 to 4 in y), and the same
% piece moved by a cut of 0.25, given as a second stage so that the last
% frame shows the piece with its hole (VertexSkeleton W010)
loops = {[0 0; 10 0; 10 5; 0 5; 0 0], [4 1; 4 4; 6 4; 6 1; 4 1]};
[~, ringSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
firstPiece = ringSkeleton(1).polytope(1);
clear vertexSkeleton
vertexSkeleton(1).polytope(1) = struct('Vertices',firstPiece.Vertices, 'Faces',firstPiece.Faces, ...
    'vector_direction_of_unit_cut',firstPiece.vector_direction_of_unit_cut);
vertexSkeleton(2).polytope(1) = struct('Vertices',firstPiece.Vertices + 0.25*firstPiece.vector_direction_of_unit_cut, ...
    'Faces',firstPiece.Faces, 'vector_direction_of_unit_cut',firstPiece.vector_direction_of_unit_cut);
cut_distance = [0; 0.25];
fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, Nframes=4, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% The last frame is filled as one shape with one hole: the outer loop
% shrunk by 0.25 on each side (9.5 x 4.5) minus the hole grown by 0.25
% (2.5 x 3.5)
filledShapes = findall(figHandle,'Type','polygon');
assert(isscalar(filledShapes));
assert(filledShapes.Shape.NumHoles==1);
assert(abs(area(filledShapes.Shape) - (9.5*4.5 - 2.5*3.5))<1E-10);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: A shape with many events still takes about 10 s
figNum = 20008;
titleString = sprintf('TEST case: A shape with many events still takes about 10 s');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The showcase warehouse has so many events that 0.6 s and 1.5 s pauses
% would add up to far more than 10 s. The pauses are then all shortened by
% one factor, to 60 percent of the total (Sean, Q038 A).
loops = fcn_VSkel_loadTestShape('showcase warehouse');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
[~, frameDelays] = fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, FigNum=[]);

assert(abs(sum(frameDelays)-10)<1E-9);
plainDelay = frameDelays(2);                   % the first frame after the start is an ordinary one
pauseDelays = frameDelays(1:end-1);
pauseDelays = pauseDelays(abs(pauseDelays-plainDelay)>1E-12);
assert(abs(sum(pauseDelays) - 6)<1E-9);       % the pauses take 60 percent of 10 s
assert(max(pauseDelays) < 1.5);               % shortened from their usual length
assert(numel(unique(round(pauseDelays,12)))==2); % short and long pauses still differ

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Walls and paths coloured by weight, light to dark blue
figNum = 20009;
titleString = sprintf('TEST case: Walls and paths coloured by weight, light to dark blue');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The 10 x 5 rectangle with bottom weight 3, the others 1: scaled, the
% bottom wall is 1 (dark blue) and the others 0 (light blue). The first
% stage of its weighted skeleton, and the same piece moved on to t = 0.5,
% given as a second stage so that the last frame shows the shrunk
% rectangle with its four corner paths (fcn_INTERNAL_twoStages). The
% bottom corners' paths, between the bottom wall (1) and a side wall (0),
% get the colour at 0.5; the top corners' paths the colour at 0.
[~, weightedSkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton([0 0; 10 0; 10 5; 0 5; 0 0], Weights=[3 1 1 1], FigNum=-1));
[cut_distance, vertexSkeleton] = fcn_INTERNAL_twoStages(weightedSkeleton(1).polytope(1), 0.5);
fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, Weights=[3 1 1 1], Nframes=4, FigNum=figNum);
sgtitle(figHandle, titleString, 'Interpreter','none');

% The colours: the blues range of the header, and the axes' colour map
% (shown by the colour bar) running through it
blueStops = [0.62 0.79 0.88; 0.26 0.57 0.78; 0.03 0.19 0.42];
fcn_INTERNAL_checkWeightColors(figHandle, blueStops);

%% TEST case: Walls and paths coloured by weight, green to red
figNum = 20010;
titleString = sprintf('TEST case: Walls and paths coloured by weight, green to red');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The same as TEST case 20009, with the green-to-red range
[~, weightedSkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton([0 0; 10 0; 10 5; 0 5; 0 0], Weights=[3 1 1 1], FigNum=-1));
[cut_distance, vertexSkeleton] = fcn_INTERNAL_twoStages(weightedSkeleton(1).polytope(1), 0.5);
fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, Weights=[3 1 1 1], WeightColors='greenred', Nframes=4, FigNum=figNum);
sgtitle(figHandle, titleString, 'Interpreter','none');

greenRedStops = [0.10 0.62 0.25; 0.93 0.68 0.05; 0.80 0.08 0.08];
fcn_INTERNAL_checkWeightColors(figHandle, greenRedStops);

%% TEST case: Equal weights all take the low end; a line segment shows both its walls
figNum = 20011;
titleString = sprintf('TEST case: Equal weights all take the low end; a line segment shows both its walls');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% All weights 2: every wall is scaled to 0, light blue, and the colour bar
% has one tick, at 2
[~, weightedSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton([0 0; 10 0; 10 5; 0 5; 0 0], Weights=[2 2 2 2], FigNum=-1);
[cut_distance, vertexSkeleton] = fcn_INTERNAL_twoStages(weightedSkeleton(1).polytope(1), 0.5);
fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, Weights=[2 2 2 2], Nframes=4, FigNum=figNum);
edgeLines = findall(figHandle,'Type','line','LineWidth',2.5);
assert(numel(edgeLines)==4);
assert(max(max(abs(vertcat(edgeLines.Color) - [0.62 0.79 0.88])))<1E-12);
colorbarHandle = findall(figHandle,'Type','colorbar');
assert(isequal(colorbarHandle.Ticks, 2));

% The whole skeleton of the rectangle with bottom weight 3 ends, at 1.25,
% as a line at y = 3.75 lying on the bottom wall (dark) and the top wall
% (light): drawn as a thick line in one colour with a thin line in the
% other on top. Shown at a time just after 1.25 (a two-stage skeleton
% again, starting from the line).
[weightedCuts, weightedSkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton([0 0; 10 0; 10 5; 0 5; 0 0], Weights=[3 1 1 1], FigNum=-1));
assert(abs(weightedCuts(2)-1.25)<1E-10);
[cut_distance, vertexSkeleton] = fcn_INTERNAL_twoStages(weightedSkeleton(2).polytope(1), 0.5);
clf(figHandle);
fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, Weights=[3 1 1 1], Nframes=4, ShowSkeleton=false, FigNum=figNum);
segmentLines = [findall(figHandle,'Type','line','LineWidth',5); findall(figHandle,'Type','line','LineWidth',2.5)];
assert(numel(segmentLines)==2);
segmentColors = sortrows(vertcat(segmentLines.Color));
assert(max(max(abs(segmentColors - sortrows([0.62 0.79 0.88; 0.03 0.19 0.42]))))<1E-12);

%% TEST case: Weights without wallIndex is an error; without Weights, the usual colours
figNum = 20012;
titleString = sprintf('TEST case: Weights without wallIndex is an error; without Weights, the usual colours');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The library's (unweighted) skeleton has no wallIndex: colouring it by
% weight is an error that says so
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 10 0; 10 5; 0 5; 0 0], FigNum=-1);
flag_errored = false;
try
    fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, Weights=[3 1 1 1]);
catch ME
    flag_errored = true;
    assert(strcmp(ME.identifier,'VSkel:animateNoWallIndex'));
    assert(contains(ME.message,'wallIndex'));
end
assert(flag_errored);

% An unknown colour range is an error
flag_errored = false;
[~, weightedSkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton([0 0; 10 0; 10 5; 0 5; 0 0], Weights=[3 1 1 1], FigNum=-1));
[cut_distance, vertexSkeleton] = fcn_INTERNAL_twoStages(weightedSkeleton(1).polytope(1), 0.5);
try
    fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, Weights=[3 1 1 1], WeightColors='rainbow');
catch ME
    flag_errored = true;
    assert(contains(ME.message,'WeightColors'));
end
assert(flag_errored);

% Without Weights, a weighted skeleton is drawn as before: blue edges,
% orange paths, no colour bar
fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, Nframes=4, FigNum=figNum);
assert(isempty(findall(figHandle,'Type','colorbar')));
shapeLines = findall(figHandle,'Type','patch');
assert(isscalar(shapeLines) && isequal(shapeLines.EdgeColor, [0 0.25 0.6]));
pathLines = findall(figHandle,'Type','line','Color',[0.9 0.4 0.1]);
assert(numel(pathLines)==4);

%% TEST case: FrameCuts: any list, below 0 and past the last event
figNum = 20013;
titleString = sprintf('TEST case: FrameCuts: any list, below 0 and past the last event');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The frames are the cuts given, in their order, a negative one included
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 4 0; 4 2; 0 2; 0 0], FigNum=-1);
frameCuts = fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, FrameCuts=[0 -0.5 0.3], FigNum=figNum);
assert(isequal(frameCuts, [0; -0.5; 0.3]));
assert(isscalar(findall(figHandle,'Type','patch')));
% Past the last event the shape is gone...
fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, FrameCuts=[0 cut_distance(end)+0.5], FigNum=figNum);
assert(isempty(findall(figHandle,'Type','patch')) && isempty(findall(figHandle,'Type','line','Color',[0 0.25 0.6])));
% ...unless its leftovers are to stay (the rectangle ends as a segment)
fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, FrameCuts=[0 cut_distance(end)+0.5], ShowLeftovers=true, FigNum=figNum);
assert(~isempty(findall(figHandle,'Type','line','Color',[0 0.25 0.6])));
% A U-shape grown past its first outward event (-0.5): no warning (W070; TEST
% case 20018 checks the outline)...
vertices = [0 0; 3 0; 3 3; 2 3; 2 1; 1 1; 1 3; 0 3; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);
lastwarn('');
fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, FrameCuts=[0 -0.6]);
assert(isempty(lastwarn));
% ...but one for a weighted skeleton, which is exact only up to that event
[weightedCuts, weightedSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton(vertices, Weights=2*ones(1,8), FigNum=-1);
warningState = warning('off','VSkel:animate:pastFirstOutwardEvent');
lastwarn('');
fcn_VSkel_animateVertexSkeleton(weightedCuts, weightedSkeleton, FrameCuts=[0 -0.6]);
[~, warningID] = lastwarn;
warning(warningState);
assert(strcmp(warningID, 'VSkel:animate:pastFirstOutwardEvent'));
% A wrong FrameCuts is an error
flag_errored = false;
try
    fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, FrameCuts=[0 NaN]);
catch ME
    flag_errored = true;
    assert(strcmp(ME.identifier, 'VSkel:animate:badFrameCuts'));
end
assert(flag_errored);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Labels on the frames
figNum = 20014;
titleString = sprintf('TEST case: Labels on the frames');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% An L-shaped room with every label: the last frame keeps them, and the
% cut label replaces the title
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 4 0; 4 1.5; 1.5 1.5; 1.5 3; 0 3; 0 0], FigNum=-1);
fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, Nframes=4, VertexLabels=true, EdgeLabels=true, CutLabel='both', FigNum=figNum);
assert(numel(findall(figHandle,'Tag','VSkel_vertexLabel'))==6);
assert(numel(findall(figHandle,'Tag','VSkel_edgeLabel'))==6);
assert(isscalar(findall(figHandle,'Tag','VSkel_cutLabel')));
axesHandle = findobj(figHandle,'Type','axes');
assert(isempty(axesHandle(1).Title.String));
% Labels that ride on the shape: the rectangle's corners merge at a cut of
% 1 into V_1 and V_2
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 4 0; 4 2; 0 2; 0 0], FigNum=-1);
fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, FrameCuts=[0 1], VertexLabels=true, LabelTracking='inherit', FigNum=figNum);
cornerLabels = findall(figHandle,'Tag','VSkel_vertexLabel');
assert(isequal(sort([cornerLabels.UserData])', [1; 2]));
% A wrong label option is an error, from the first frame
flag_errored = false;
try
    fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, Nframes=2, VertexLabels=struct('Side','inside'), FigNum=figNum);
catch ME
    flag_errored = true;
    assert(contains(ME.message, 'Side is for EdgeLabels only'));
end
assert(flag_errored);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Wrong inputs and options are errors
% (VertexSkeleton W014: the checks no case reached)
figNum = 20015;
titleString = sprintf('TEST case: Wrong inputs and options are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 4 0; 4 2; 0 2; 0 0], FigNum=-1);
[weightedCuts, weightedSkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton([0 0; 10 0; 10 5; 0 5; 0 0], Weights=[3 1 1 1], FigNum=-1));
% Each case: the whole argument list, and the text the error message must
% contain
badCases = {
    {cut_distance, vertexSkeleton(1)},                               'one entry per cut distance';
    {cut_distance, vertexSkeleton, 'GifFile', 7},                    'GifFile option';
    {cut_distance, vertexSkeleton, 'ShortPause', -1},                'must each be one number, 0 or more';
    {cut_distance, vertexSkeleton, 'Nframes', 2.5},                  'Nframes option';
    {cut_distance, vertexSkeleton, 'FrameSize', [480 20]},           'FrameSize option';
    {cut_distance, vertexSkeleton, 'Weights', [1 NaN 1 1]},          'Weights option must be a vector';
    {weightedCuts, weightedSkeleton, 'Weights', [3 1]},              'has 2 weights, but the skeleton names wall 4';
    {cut_distance, vertexSkeleton, 'ShowLeftovers', [true false]},   'ShowLeftovers option'};
for ith_case = 1:size(badCases,1)
    flag_errored = false;
    try
        fcn_VSkel_animateVertexSkeleton(badCases{ith_case,1}{:});
    catch ME
        flag_errored = true;
        assert(contains(ME.message, badCases{ith_case,2}), 'Case %.0f: the message was: %s', ith_case, ME.message);
    end
    assert(flag_errored);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A GIF with labels gets more colours
% With labels, the GIF's colour map has 256 colours (the most a GIF holds;
% 32 without labels or weights), for the shades of smoothed text
% (VertexSkeleton W014)
figNum = 20016;
titleString = sprintf('TEST case: A GIF with labels gets more colours');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 4 0; 4 1.5; 1.5 1.5; 1.5 3; 0 3; 0 0], FigNum=-1);
gifFile = fullfile(tempdir,'VSkel_test_labelColours.gif');
frameCuts = fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, GifFile=gifFile, Nframes=2, VertexLabels=true, FigNum=[]);
gifInfo = imfinfo(gifFile);
assert(numel(gifInfo)==numel(frameCuts));
assert(size(gifInfo(1).ColorTable,1) > 32);

% The frames were drawn hidden: no figure is left open
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A weighted piece with a hole is filled with the hole left open
% The ring of TEST case 20007 (a 10 x 5 rectangle with a hole from 4 to 6
% in x and 1 to 4 in y), with a wall number for each of its 8 faces and
% the weights 1 to 8, so that it is drawn as a weighted piece. Its last
% frame, at a cut of 0.25, is filled as one shape with one hole: 9.5 x 4.5
% minus 2.5 x 3.5 (VertexSkeleton W014)
figNum = 20017;
titleString = sprintf('TEST case: A weighted piece with a hole is filled with the hole left open');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

loops = {[0 0; 10 0; 10 5; 0 5; 0 0], [4 1; 4 4; 6 4; 6 1; 4 1]};
[~, ringSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
firstPiece = ringSkeleton(1).polytope(1);
clear vertexSkeleton
vertexSkeleton(1).polytope(1) = struct('Vertices',firstPiece.Vertices, 'Faces',firstPiece.Faces, ...
    'vector_direction_of_unit_cut',firstPiece.vector_direction_of_unit_cut, 'wallIndex',(1:8)');
vertexSkeleton(2).polytope(1) = struct('Vertices',firstPiece.Vertices + 0.25*firstPiece.vector_direction_of_unit_cut, ...
    'Faces',firstPiece.Faces, 'vector_direction_of_unit_cut',firstPiece.vector_direction_of_unit_cut, 'wallIndex',(1:8)');
cut_distance = [0; 0.25];
fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, Weights=1:8, Nframes=4, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

filledShapes = findall(figHandle,'Type','polygon');
assert(isscalar(filledShapes));
assert(filledShapes.Shape.NumHoles==1);
assert(abs(area(filledShapes.Shape) - (9.5*4.5 - 2.5*3.5))<1E-10);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: A shape grown past its outward events
% (VertexSkeleton W070)
figNum = 20018;
titleString = sprintf('TEST case: A shape grown past its outward events');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The U of TEST case 20013, by hand: at -0.4 it still has all 8 corners,
% each moved out along its own unit-cut vector; its gap closes at -0.5, so at
% -1 it is a square from -1 to 4, with one more corner in the middle of its
% top, and the axis has room for all of it
vertices = [0 0; 3 0; 3 3; 2 3; 2 1; 1 1; 1 3; 0 3; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);
fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, FrameCuts=[0 -0.4], FigNum=figNum);
drawnShape = findall(figHandle,'Type','patch');
grownCorners = vertexSkeleton(1).polytope(1).Vertices - 0.4*vertexSkeleton(1).polytope(1).vector_direction_of_unit_cut;
assert(isequal(unique([drawnShape.XData drawnShape.YData],'rows'), unique(grownCorners,'rows')));
fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, FrameCuts=[0 -1], VertexLabels=true, EdgeLabels=true, LabelTracking='inherit', FigNum=figNum);
drawnShape = findall(figHandle,'Type','patch');
assert(max(max(abs(unique([drawnShape.XData drawnShape.YData],'rows') - [-1 -1; -1 4; 1.5 4; 4 -1; 4 4]))) < 1E-9);
assert(isequal(sort([findall(figHandle,'Tag','VSkel_vertexLabel').UserData]), [1 2 3 4 8]));
assert(isequal(sort([findall(figHandle,'Tag','VSkel_edgeLabel').UserData]), [1 2 3 7 8]));
axesHandle = findall(figHandle,'Type','axes');
assert(axesHandle.XLim(1) < -1 && axesHandle.XLim(2) > 4 && axesHandle.YLim(1) < -1 && axesHandle.YLim(2) > 4);

% With Weights, all 1: past the event every edge still has a wall (all of
% them light blue, the low end)
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton(vertices, FigNum=-1);
fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, FrameCuts=[0 -1], Weights=ones(1,8), FigNum=figNum);
edgeLines = findall(figHandle,'Type','line','LineWidth',2.5);
assert(numel(edgeLines)==5);
assert(max(max(abs(vertcat(edgeLines.Color) - [0.62 0.79 0.88]))) < 1E-12);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


%% TEST case: A merged wall is coloured by its merged weight
% (VertexSkeleton W071)
figNum = 20019;
titleString = sprintf('TEST case: A merged wall is coloured by its merged weight');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% A step whose two right walls, of weights 3 and 1, are merged at t = 0.5 at
% x = 8.5 into one of weight 2, halfway between the smallest weight and the
% largest: the middle blue. At t = 1 it is at x = 7.5. (By Weights(wallIndex)
% it was dark blue, the colour of weight 3.) The paths its two corners make
% after 0.5, between it (0.5, scaled) and a wall of weight 1 (0), are the
% colour at 0.25
warningState = warning('off','VSkel:weightedParallelMerged'); % expected: this case is about a merge
stepWeights = [1 3 1 1 1 1];
[cut_distance, vertexSkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton([0 0; 10 0; 10 4; 9 4; 9 8; 0 8; 0 0], Weights=stepWeights, FigNum=-1));
warning(warningState);
fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, FrameCuts=[0 1], Weights=stepWeights, FigNum=figNum);
sgtitle(figHandle, titleString, 'Interpreter','none');
edgeLines = findall(figHandle,'Type','line','LineWidth',2.5);
flagRight = arrayfun(@(oneLine) all(abs(oneLine.XData - 7.5)<1E-9), edgeLines);
assert(numel(edgeLines)==4 && sum(flagRight)==1);
assert(max(abs(edgeLines(flagRight).Color - [0.26 0.57 0.78]))<1E-12);
assert(max(max(abs(vertcat(edgeLines(~flagRight).Color) - [0.62 0.79 0.88])))<1E-12);
pathLines = findall(figHandle,'Type','line','LineWidth',1.5);
flagFromMerged = arrayfun(@(oneLine) abs(oneLine.XData(1) - 8.5)<1E-9 && abs(oneLine.XData(2) - 7.5)<1E-9, pathLines);
assert(sum(flagFromMerged)==2);
assert(max(max(abs(vertcat(pathLines(flagFromMerged).Color) - [0.44 0.68 0.83])))<1E-12);
% A skeleton without wallWeight (saved before the field was added) is
% coloured by Weights(wallIndex), as before
for ith_depth = 1:numel(vertexSkeleton)
    vertexSkeleton(ith_depth).polytope = rmfield(vertexSkeleton(ith_depth).polytope,'wallWeight');
end
fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, FrameCuts=[0 1], Weights=stepWeights, FigNum=figNum);
edgeLines = findall(figHandle,'Type','line','LineWidth',2.5);
flagRight = arrayfun(@(oneLine) all(abs(oneLine.XData - 7.5)<1E-9), edgeLines);
assert(max(abs(edgeLines(flagRight).Color - [0.03 0.19 0.42]))<1E-12);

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

vertices = [0 0; 10 0; 10 5; 0 5; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, -1);
[frameCuts, frameDelays] = fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, FigNum=[]);

assert(abs(sum(frameDelays)-10)<1E-10);
assert(abs(frameCuts(end)-cut_distance(end))<1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

vertices = [0 0; 10 0; 10 5; 0 5; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, -1);
[frameCuts, frameDelays] = fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, FigNum=-1);

assert(abs(sum(frameDelays)-10)<1E-10);
assert(abs(frameCuts(end)-cut_distance(end))<1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 50;
vertices = [0 0; 10 0; 10 5; 0 5; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, -1);

% Only the timing is worked out here (no GIF, no figure), so this is quick
tic;
for ith_test = 1:Niterations
    [frameCuts, frameDelays] = fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, FigNum=[]);
end
slow_method = toc;

tic;
for ith_test = 1:Niterations
    [frameCuts, frameDelays] = fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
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

    %% Fails because the skeleton is in the old form (a lower-case vertices field, closed loops)
    oldSkeleton(1).polytope(1).vertices = [0 0; 1 0; 1 1; 0 0];
    oldSkeleton(1).polytope(1).vector_direction_of_unit_cut = [1 2.4; -2.4 -1; 1 -1; 1 2.4];
    fcn_VSkel_animateVertexSkeleton(0, oldSkeleton);

    %% Fails because vertexSkeleton has a different number of entries than cut_distance
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 1 0; 1 1; 0 0], -1);
    fcn_VSkel_animateVertexSkeleton([cut_distance; 5], vertexSkeleton);

    %% Fails because a pause is negative
    fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, ShortPause=-1);

    %% Fails because the option name is misspelled
    fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, GifFiel='a.gif');

    %% Fails because Weights is given for a skeleton without wallIndex (the library's)
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 10 0; 10 5; 0 5; 0 0], -1);
    fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, Weights=[3 1 1 1]);

    %% Fails because the colour range is unknown
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton([0 0; 10 0; 10 5; 0 5; 0 0], Weights=[3 1 1 1]);
    fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, Weights=[3 1 1 1], WeightColors='rainbow');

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

%% fcn_INTERNAL_twoStages
function [cut_distance, vertexSkeleton] = fcn_INTERNAL_twoStages(onePiece, timeStep)
% A two-stage skeleton made from one piece: the piece as it is, and the
% same piece moved on by timeStep, so that the animation's last frame shows
% the piece part way through its shrinking
movedPiece = onePiece;
movedPiece.Vertices = onePiece.Vertices + timeStep*onePiece.vector_direction_of_unit_cut;
vertexSkeleton = struct('polytope',{onePiece, movedPiece});
cut_distance = [0; timeStep];
end % Ends fcn_INTERNAL_twoStages

%% fcn_INTERNAL_quiet
function varargout = fcn_INTERNAL_quiet(skeletonCall)
% Runs a weighted-skeleton call with its expected warning kept off the
% screen: the test rectangle's bottom wall (weight 3) and top wall (weight
% 1) meet head-on, which the weighted skeleton marks as uncertain with
% 'VSkel:weightedUnequalSqueeze' (its own test script checks that warning)
warningState = warning;
restoreWarnings = onCleanup(@() warning(warningState));
warning('off','VSkel:weightedUnequalSqueeze');
varargout = cell(1,max(nargout,1));
[varargout{:}] = skeletonCall();
end % Ends fcn_INTERNAL_quiet

%% fcn_INTERNAL_checkWeightColors
function fcn_INTERNAL_checkWeightColors(figHandle, colorStops)
% The checks of TEST cases 20009 and 20010, on the last frame of the 10 x
% 5 rectangle with bottom weight 3 at t = 0.5: the colour map is the range
% given by colorStops, the bottom edge has the colour at 1 and the other
% edges the colour at 0, the bottom corners' paths the colour at 0.5 and
% the top corners' paths the colour at 0, and the colour bar is labelled
% with the smallest and largest weights

% The axes' colour map runs through the three colours
axesHandle = findall(figHandle,'Type','axes');
assert(isscalar(axesHandle));
colorMap = axesHandle.Colormap;
assert(max(abs(colorMap(1,:) - colorStops(1,:)))<1E-12);
assert(max(abs(colorMap(end,:) - colorStops(3,:)))<1E-12);
colorAt = @(scaledValue) interp1(linspace(0,1,size(colorMap,1))', colorMap, scaledValue);
assert(max(abs(colorAt(0.5) - colorStops(2,:)))<0.01);

% The edges of the shape (drawn 2.5 wide): the bottom one, now at
% y = 3*0.5 = 1.5, dark; the others light
edgeLines = findall(figHandle,'Type','line','LineWidth',2.5);
assert(numel(edgeLines)==4);
for ith_line = 1:numel(edgeLines)
    if all(abs(edgeLines(ith_line).YData - 1.5)<1E-9)
        expectedValue = 1;
    else
        expectedValue = 0;
    end
    assert(max(abs(edgeLines(ith_line).Color - colorAt(expectedValue)))<1E-9);
end

% The original shape, drawn thin (1 wide) in its walls' colours: the
% bottom wall, at y = 0, dark; the others light
outlineLines = findall(figHandle,'Type','line','LineWidth',1);
assert(numel(outlineLines)==4);
for ith_line = 1:numel(outlineLines)
    if all(abs(outlineLines(ith_line).YData)<1E-9)
        expectedValue = 1;
    else
        expectedValue = 0;
    end
    assert(max(abs(outlineLines(ith_line).Color - colorAt(expectedValue)))<1E-9);
end

% The paths of the corners (drawn 1.5 wide): from the bottom corners, the
% average of 1 and 0; from the top corners, 0
pathLines = findall(figHandle,'Type','line','LineWidth',1.5);
assert(numel(pathLines)==4);
for ith_line = 1:numel(pathLines)
    if abs(pathLines(ith_line).YData(1))<1E-9
        assert(max(abs(pathLines(ith_line).Color - colorAt(0.5)))<0.01);
        assert(max(abs(pathLines(ith_line).Color - colorStops(2,:)))<1E-12);
    else
        assert(max(abs(pathLines(ith_line).Color - colorAt(0)))<1E-9);
    end
end

% The colour bar
colorbarHandle = findall(figHandle,'Type','colorbar');
assert(isscalar(colorbarHandle));
assert(isequal(colorbarHandle.Ticks, [1 3]));
assert(contains(colorbarHandle.Label.String, 'Wall weight, low to high'));
end % Ends fcn_INTERNAL_checkWeightColors
