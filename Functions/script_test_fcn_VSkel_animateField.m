% script_test_fcn_VSkel_animateField.m
% tests fcn_VSkel_animateField.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write, card #1 (fields of shapes) plan step 2, W035

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: A field grown from its seeds, in a figure
figNum = 10001;
titleString = sprintf('DEMO case: A field grown from its seeds, in a figure');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A field of three shapes: a small square, a large square, an L
loopsList = {[0 0; 2 0; 2 2; 0 2; 0 0], ...
    [4 0; 8 0; 8 4; 4 4; 4 0], ...
    [10 0; 14 0; 14 1.5; 11.5 1.5; 11.5 4; 10 4; 10 0]};
field = fcn_VSkel_fieldBuild(loopsList, FigNum=-1);

% The expansions to show, one frame each
values = linspace(0, 2.5, 11);

% The call, exactly as you would type it:
%   field       - the field, from fcn_VSkel_fieldBuild
%   values      - one common expansion per frame
%   Alignment   - 'expansion': every member grows from its own seed
%   FieldLabels - write each member's e at its centre
%   FigNum      - the figure to draw the frames in
[frameOutlines, frameCuts, frameExpansions] = fcn_VSkel_animateField(field, values, Alignment='expansion', FieldLabels='expansion', FigNum=figNum);

% For automatic testing only: check the results
% Check variable types and sizes
assert(iscell(frameOutlines) && isequal(size(frameOutlines), [11 3]));
assert(isequal(size(frameCuts), [11 3]));
assert(isequal(size(frameExpansions), [11 3]));

% Check variable values: every member has the frame's expansion
assert(max(max(abs(frameExpansions - values(:)*ones(1,3)))) < 1E-12);

% Make sure plot opened up: find this case's figure by its number (never
% gcf: in hidden runs MATLAB can make an earlier figure current)
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(figHandle));
assert(~isempty(findobj(figHandle,'Type','polygon')));
assert(~isempty(findobj(figHandle,'Type','text')));

%% DEMO case: A field cut by one amount, saved as a GIF
figNum = 10002;
titleString = sprintf('DEMO case: A field cut by one amount, saved as a GIF');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The same field of three shapes
loopsList = {[0 0; 2 0; 2 2; 0 2; 0 0], ...
    [4 0; 8 0; 8 4; 4 4; 4 0], ...
    [10 0; 14 0; 14 1.5; 11.5 1.5; 11.5 4; 10 4; 10 0]};
field = fcn_VSkel_fieldBuild(loopsList, FigNum=-1);

% For automatic testing only: a GIF file in a temporary folder
gifFile = [tempname '.gif'];

% The call, exactly as you would type it:
%   field   - the field, from fcn_VSkel_fieldBuild
%   []      - the default values: 41 cuts from 0 to the largest final cut
%   GifFile - the GIF file to write
%   FigNum  - the figure to draw the frames in
fcn_VSkel_animateField(field, [], GifFile=gifFile, FigNum=figNum);

% For automatic testing only: check the GIF, then delete it
gifInfo = imfinfo(gifFile);
assert(numel(gifInfo) == 41);
delete(gifFile);

% Make sure plot opened up
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(figHandle));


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

%% TEST case: Each frame equals fcn_VSkel_fieldAtValue at that value
figNum = 20001;
titleString = sprintf('TEST case: Each frame equals fcn_VSkel_fieldAtValue at that value');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

loopsList = {[0 0; 2 0; 2 2; 0 2; 0 0], [3 0; 5 0; 5 2; 3 2; 3 0]};
field = fcn_VSkel_fieldBuild(loopsList, FigNum=-1);
values = [-0.6 -0.2 0 0.4 0.9];
for contactOption = {'overlap','merge','stop'}
    frameOutlines = fcn_VSkel_animateField(field, values, Contact=contactOption{1});
    for ith_frame = 1:numel(values)
        outlines = fcn_VSkel_fieldAtValue(field, values(ith_frame), Contact=contactOption{1});
        assert(isequaln(frameOutlines(ith_frame,:), outlines(:)'));
    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The default values
figNum = 20002;
titleString = sprintf('TEST case: The default values');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% 41 values from 0 to the largest final cut ('cut'), or to 1.3 times it
% ('expansion')
field = fcn_VSkel_fieldBuild({[0 0; 2 0; 2 2; 0 2; 0 0], [4 0; 8 0; 8 4; 4 4; 4 0]}, FigNum=-1);
[~, frameCuts] = fcn_VSkel_animateField(field, []);
assert(isequal(size(frameCuts), [41 2]));
assert(abs(frameCuts(end,1) - 2) < 1E-12);
[~, ~, frameExpansions] = fcn_VSkel_animateField(field, [], Alignment='expansion');
assert(abs(frameExpansions(end,1) - 2.6) < 1E-12);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Members grow past a closed gap, with no warning (Q189 A)
figNum = 20003;
titleString = sprintf('TEST case: Members grow past a closed gap, with no warning (Q189 A)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The notch of this shape closes at a growth of 0.5
notchShape = [0 0; 5 0; 5 3; 3 3; 3 1; 2 1; 2 3; 0 3; 0 0];
field = fcn_VSkel_fieldBuild({notchShape}, FigNum=-1);
lastwarn('');
[frameOutlines, frameCuts] = fcn_VSkel_animateField(field, [0 -0.4 -0.8]);
assert(isempty(lastwarn));
assert(max(abs(frameCuts - [0; -0.4; -0.8])) < 1E-12);
% After the notch has closed, only the four outer corners are left
lastPoints = frameOutlines{3}(~isnan(frameOutlines{3}(:,1)),:);
assert(max(abs([min(lastPoints) max(lastPoints)] - [-0.8 -0.8 5.8 3.8])) < 1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A GIF is written without a figure, with labels
figNum = 20004;
titleString = sprintf('TEST case: A GIF is written without a figure, with labels');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

field = fcn_VSkel_fieldBuild({[0 0; 2 0; 2 2; 0 2; 0 0], [3 0; 5 0; 5 2; 3 2; 3 0]}, FigNum=-1);
gifFile = [tempname '.gif'];
figuresBefore = numel(findall(groot,'Type','figure'));
fcn_VSkel_animateField(field, [0 0.3 0.6], FieldLabels='both', GifFile=gifFile, FrameSize=[320 200]);
gifInfo = imfinfo(gifFile);
assert(numel(gifInfo) == 3);
assert(gifInfo(1).Width == 320 && gifInfo(1).Height == 200);
delete(gifFile);
% The hidden figure used for the frames is closed again
assert(numel(findall(groot,'Type','figure')) == figuresBefore);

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

field = fcn_VSkel_fieldBuild({[0 0; 2 0; 2 2; 0 2; 0 0]}, FigNum=-1);
[~, frameCuts] = fcn_VSkel_animateField(field, [0 0.5], FigNum=[]);
assert(isequal(frameCuts, [0; 0.5]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Fast mode gives the same result as normal mode
field = fcn_VSkel_fieldBuild({[0 0; 2 0; 2 2; 0 2; 0 0], [4 0; 8 0; 8 4; 4 4; 4 0]}, FigNum=-1);
[outlinesNormal, cutsNormal] = fcn_VSkel_animateField(field, [0 0.5 1.2], FigNum=[]);
[outlinesFast, cutsFast] = fcn_VSkel_animateField(field, [0 0.5 1.2], FigNum=-1);
assert(isequaln(outlinesNormal, outlinesFast));
assert(isequal(cutsNormal, cutsFast));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 20;
field = fcn_VSkel_fieldBuild({[0 0; 2 0; 2 2; 0 2; 0 0], [4 0; 8 0; 8 4; 4 4; 4 0]}, FigNum=-1);

tic;
for ith_test = 1:Niterations
    fcn_VSkel_animateField(field, [0 0.5 1.2], FigNum=[]);
end
slow_method = toc;

tic;
for ith_test = 1:Niterations
    fcn_VSkel_animateField(field, [0 0.5 1.2], FigNum=-1);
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

    %% Fails because the field is not one from fcn_VSkel_fieldBuild
    fcn_VSkel_animateField(struct('Cuts', 0), [0 1]);

    %% Fails because the values are not numbers
    field = fcn_VSkel_fieldBuild({[0 0; 2 0; 2 2; 0 2; 0 0]});
    fcn_VSkel_animateField(field, 'all');

    %% Fails because FieldLabels is not a known word
    field = fcn_VSkel_fieldBuild({[0 0; 2 0; 2 2; 0 2; 0 0]});
    fcn_VSkel_animateField(field, [0 1], FieldLabels='names');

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

% (none)
