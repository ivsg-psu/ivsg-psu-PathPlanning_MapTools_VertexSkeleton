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
