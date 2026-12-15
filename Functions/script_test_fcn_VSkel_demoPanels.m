% script_test_fcn_VSkel_demoPanels.m
% tests fcn_VSkel_demoPanels.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the code (VertexSkeleton W024, Q041 A)
% - the slower and faster buttons and keys (T005, D027): TEST 20008, and
%   % the keyboard case 20003
% - tiles a step makes are cleared before the next step (W025, D039):
%   % TEST 20009
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST cases for lines no test ran (coverage, VertexSkeleton W014):
%   % 20010 (more wrong panels and options are errors) and 20011 (a hidden
%   % figure does not wait, with WaitAtEnd left at its default; a key
%   % pressed after the figure is closed does nothing)

% TO-DO:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: A square, then the square shrinking in 10 steps
figNum = 10001;
titleString = sprintf('DEMO case: A square, then the square shrinking in 10 steps');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The panels: each has its narration (Lines), its number of steps
% (Nsteps), how long each step shows while playing (Seconds), and a
% function that draws it from scratch at any step (DrawFcn)
panels(1).Lines = {'A 1 x 1 square'};
panels(1).Nsteps = 1;
panels(1).Seconds = 1;
panels(1).DrawFcn = @(axesHandle, stepIndex) fcn_INTERNAL_drawSquare(axesHandle, 0);
panels(2).Lines = {'The square shrinking: each wall moves in by 0.05 per step'};
panels(2).Nsteps = 10;
panels(2).Seconds = 0.2;
panels(2).DrawFcn = @(axesHandle, stepIndex) fcn_INTERNAL_drawSquare(axesHandle, 0.05*stepIndex);

% The call, exactly as you would type it:
%   panels    - the panels, above
%   Goal      - the first line of the title
%   WaitAtEnd - false: return once it has played (true, the default,
%               keeps the figure for the reader to step through, until
%               they close it)
%   FigNum    - the figure to use
demoFigure = fcn_VSkel_demoPanels(panels, Goal='Demo: a square', WaitAtEnd=false, FigNum=figNum);

% For automatic testing only: check the results. It played to the end of
% the last panel, and stopped.
state = getappdata(demoFigure, 'demoPanelsState');
assert(2==state.Panel && 10==state.Step && ~state.IsPlaying);
assert(contains(get(findobj(demoFigure,'Tag','demoPanels_label'),'String'), 'Panel 2 of 2, step 10 of 10'));

% Make sure plot opened up: this case's figure has axes and seven buttons
assert(~isempty(findobj(demoFigure,'Type','axes')));
assert(7==numel(findobj(demoFigure,'Style','pushbutton')));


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

%% TEST case: Opens paused at a chosen panel, with its title and label
figNum = 20001;
titleString = sprintf('TEST case: Opens paused at a chosen panel, with its title and label');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter);
demoFigure = fcn_VSkel_demoPanels(panels, Goal='Test goal', StartPanel=2, AutoPlay=false, WaitAtEnd=false, FigNum=figNum);

state = getappdata(demoFigure, 'demoPanelsState');
assert(2==state.Panel && 1==state.Step && ~state.IsPlaying);

% The text at the top: the goal with the count (bold), then the panel's
% lines and the step's lines (text boxes, found with findall)
goalText = get(findall(demoFigure,'Tag','demoPanels_goal'),'String');
assert(strcmp(goalText, 'Test goal   [Panel 2 of 3, step 1 of 4]'));
narrationText = get(findall(demoFigure,'Tag','demoPanels_narration'),'String');
assert(isequal(narrationText, {'Panel two'; 'drawn: panel 2, step 1'}));
% The axes' own title is left empty
assert(isempty(get(get(findobj(demoFigure,'Type','axes'),'Title'),'String')));

% The label and the Play button say it is paused
assert(contains(get(findobj(demoFigure,'Tag','demoPanels_label'),'String'), 'Panel 2 of 3, step 1 of 4'));
assert(strcmp(get(findobj(demoFigure,'Tag','demoPanels_play'),'String'), 'Play'));

% Drawn once
assert(1==drawCounter('2'));

% Make sure plot opened up
assert(~isempty(findobj(demoFigure,'Type','axes')));

%% TEST case: The step and panel buttons move back and forward
figNum = 20002;
titleString = sprintf('TEST case: The step and panel buttons move back and forward');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter);
demoFigure = fcn_VSkel_demoPanels(panels, AutoPlay=false, WaitAtEnd=false, FigNum=figNum);

% From panel 1 (one step): step forward goes to panel 2, step 1
fcn_INTERNAL_press(demoFigure, 'demoPanels_nextStep');
assert(isequal(fcn_INTERNAL_where(demoFigure), [2 1]));
% Three more steps: panel 2, step 4; one more: panel 3, step 1
for ith_press = 1:3
    fcn_INTERNAL_press(demoFigure, 'demoPanels_nextStep');
end
assert(isequal(fcn_INTERNAL_where(demoFigure), [2 4]));
fcn_INTERNAL_press(demoFigure, 'demoPanels_nextStep');
assert(isequal(fcn_INTERNAL_where(demoFigure), [3 1]));
% Step back from panel 3, step 1: the LAST step of panel 2
fcn_INTERNAL_press(demoFigure, 'demoPanels_previousStep');
assert(isequal(fcn_INTERNAL_where(demoFigure), [2 4]));
% Panel back: panel 1, step 1; again: stays there
fcn_INTERNAL_press(demoFigure, 'demoPanels_previousPanel');
assert(isequal(fcn_INTERNAL_where(demoFigure), [1 1]));
fcn_INTERNAL_press(demoFigure, 'demoPanels_previousPanel');
assert(isequal(fcn_INTERNAL_where(demoFigure), [1 1]));
% Step back at the very start: stays there
fcn_INTERNAL_press(demoFigure, 'demoPanels_previousStep');
assert(isequal(fcn_INTERNAL_where(demoFigure), [1 1]));
% Panel forward twice: panel 3; again: stays there
fcn_INTERNAL_press(demoFigure, 'demoPanels_nextPanel');
fcn_INTERNAL_press(demoFigure, 'demoPanels_nextPanel');
fcn_INTERNAL_press(demoFigure, 'demoPanels_nextPanel');
assert(isequal(fcn_INTERNAL_where(demoFigure), [3 1]));
% Step forward to the last step, then once more: stays there
fcn_INTERNAL_press(demoFigure, 'demoPanels_nextStep');
fcn_INTERNAL_press(demoFigure, 'demoPanels_nextStep');
assert(isequal(fcn_INTERNAL_where(demoFigure), [3 2]));

% Every move redraws from scratch: the axes hold only what the last draw
% made (one line)
assert(isscalar(findobj(findobj(demoFigure,'Type','axes'),'Type','line')));

% Make sure plot opened up
assert(~isempty(findobj(demoFigure,'Type','axes')));

%% TEST case: The keyboard does what the buttons do
figNum = 20003;
titleString = sprintf('TEST case: The keyboard does what the buttons do');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter);
demoFigure = fcn_VSkel_demoPanels(panels, AutoPlay=false, WaitAtEnd=false, FigNum=figNum);
keyFcn = get(demoFigure, 'WindowKeyPressFcn');

keyFcn(demoFigure, struct('Key','downarrow'));   % next panel
assert(isequal(fcn_INTERNAL_where(demoFigure), [2 1]));
keyFcn(demoFigure, struct('Key','rightarrow'));  % next step
assert(isequal(fcn_INTERNAL_where(demoFigure), [2 2]));
keyFcn(demoFigure, struct('Key','leftarrow'));   % previous step
assert(isequal(fcn_INTERNAL_where(demoFigure), [2 1]));
keyFcn(demoFigure, struct('Key','pagedown'));    % next panel
assert(isequal(fcn_INTERNAL_where(demoFigure), [3 1]));
keyFcn(demoFigure, struct('Key','uparrow'));     % previous panel
assert(isequal(fcn_INTERNAL_where(demoFigure), [2 1]));
keyFcn(demoFigure, struct('Key','x'));           % any other key: nothing
assert(isequal(fcn_INTERNAL_where(demoFigure), [2 1]));
% Plus and minus change the speed (read from the typed character), not
% the place
keyFcn(demoFigure, struct('Key','equal','Character','+'));
state = getappdata(demoFigure, 'demoPanelsState');
assert(1.5==state.PlaySpeed && isequal(fcn_INTERNAL_where(demoFigure), [2 1]));
keyFcn(demoFigure, struct('Key','hyphen','Character','-'));
keyFcn(demoFigure, struct('Key','subtract','Character','-'));
state = getappdata(demoFigure, 'demoPanelsState');
assert(abs(state.PlaySpeed-2/3) < 1E-12);
% The space bar plays (the loop is not running here, so it only marks it)
keyFcn(demoFigure, struct('Key','space'));
state = getappdata(demoFigure, 'demoPanelsState');
assert(state.IsPlaying);
assert(strcmp(get(findobj(demoFigure,'Tag','demoPanels_play'),'String'), 'Pause'));

% Make sure plot opened up
assert(~isempty(findobj(demoFigure,'Type','axes')));

%% TEST case: Playing goes through every step once, then stops
figNum = 20004;
titleString = sprintf('TEST case: Playing goes through every step once, then stops');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter);
demoFigure = fcn_VSkel_demoPanels(panels, PlaySpeed=1000, WaitAtEnd=false, FigNum=figNum);

state = getappdata(demoFigure, 'demoPanelsState');
assert(3==state.Panel && 2==state.Step && ~state.IsPlaying);
% Each step drawn once: panel 1 once, panel 2 four times, panel 3 twice
assert(1==drawCounter('1') && 4==drawCounter('2') && 2==drawCounter('3'));
% Play from the very end starts again at the first panel
fcn_INTERNAL_press(demoFigure, 'demoPanels_play');
assert(isequal(fcn_INTERNAL_where(demoFigure), [1 1]));

% Make sure plot opened up
assert(~isempty(findobj(demoFigure,'Type','axes')));

%% TEST case: The figure is found by its Tag and reused
figNum = 20005;
titleString = sprintf('TEST case: The figure is found by its Tag and reused');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter);
firstFigure = fcn_VSkel_demoPanels(panels, FigureTag='test_demoPanels_tag', AutoPlay=false, WaitAtEnd=false);
secondFigure = fcn_VSkel_demoPanels(panels, FigureTag='test_demoPanels_tag', AutoPlay=false, WaitAtEnd=false);
assert(firstFigure==secondFigure);
assert(isscalar(findobj(groot,'Type','figure','Tag','test_demoPanels_tag')));
% Cleared before reuse: still seven buttons, not fourteen
assert(7==numel(findobj(secondFigure,'Style','pushbutton')));
close(secondFigure);

%% TEST case: Seconds may be given per step
figNum = 20006;
titleString = sprintf('TEST case: Seconds may be given per step');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter);
panels(2).Seconds = [0.1 0.2 0.3 0.4];
demoFigure = fcn_VSkel_demoPanels(panels, PlaySpeed=1000, WaitAtEnd=false, FigNum=figNum);
state = getappdata(demoFigure, 'demoPanelsState');
assert(3==state.Panel && 2==state.Step);

% Make sure plot opened up
assert(~isempty(findobj(demoFigure,'Type','axes')));

%% TEST case: Wrong panels and options are errors
figNum = 20007;
titleString = sprintf('TEST case: Wrong panels and options are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

drawCounter = containers.Map('KeyType','char','ValueType','double');
goodPanels = fcn_INTERNAL_threePanels(drawCounter);
badCases = {
    {struct('Lines',{{'x'}})},                      'VSkel:demoPanels:badPanels';  % fields missing
    {fcn_INTERNAL_setField(goodPanels,1,'Nsteps',0)}, 'VSkel:demoPanels:badPanels';  % no steps
    {fcn_INTERNAL_setField(goodPanels,2,'Seconds',[1 2])}, 'VSkel:demoPanels:badPanels'; % wrong number of Seconds
    {fcn_INTERNAL_setField(goodPanels,1,'DrawFcn','draw')}, 'VSkel:demoPanels:badPanels'; % not a function
    {goodPanels, 'StartPanel', 4},                  'VSkel:demoPanels:badOption';  % past the last panel
    {goodPanels, 'PlaySpeed', 0},                   'VSkel:demoPanels:badOption'};
for ith_case = 1:size(badCases,1)
    flag_errored = false;
    try
        fcn_VSkel_demoPanels(badCases{ith_case,1}{:}, 'AutoPlay', false, 'WaitAtEnd', false, 'FigNum', figNum);
    catch ME
        flag_errored = true;
        assert(strcmp(ME.identifier, badCases{ith_case,2}));
    end
    assert(flag_errored);
end
close all;

% Make sure plot did NOT stay open
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Slower and faster change the speed without pausing
figNum = 20008;
titleString = sprintf('TEST case: Slower and faster change the speed without pausing');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter);
demoFigure = fcn_VSkel_demoPanels(panels, StartPanel=2, AutoPlay=false, WaitAtEnd=false, FigNum=figNum);
labelHandle = findobj(demoFigure,'Tag','demoPanels_label');
assert(contains(get(labelHandle,'String'), 'speed x1'));

% Faster: up the ladder 1, 1.5, 2, 3, 4, and it stays at 4
expectedSpeeds = [1.5 2 3 4 4];
for ith_press = 1:numel(expectedSpeeds)
    fcn_INTERNAL_press(demoFigure, 'demoPanels_faster');
    state = getappdata(demoFigure, 'demoPanelsState');
    assert(expectedSpeeds(ith_press)==state.PlaySpeed);
end
assert(contains(get(labelHandle,'String'), 'speed x4'));
% Slower: down to 0.25, and it stays there
for ith_press = 1:10
    fcn_INTERNAL_press(demoFigure, 'demoPanels_slower');
end
state = getappdata(demoFigure, 'demoPanelsState');
assert(0.25==state.PlaySpeed);
assert(contains(get(labelHandle,'String'), 'speed x0.25'));
% The place did not move, nothing was redrawn, and playing was not changed
assert(isequal(fcn_INTERNAL_where(demoFigure), [2 1]) && ~state.IsPlaying);
assert(1==drawCounter('2'));
% While playing, a speed change does not pause
fcn_INTERNAL_press(demoFigure, 'demoPanels_play');
fcn_INTERNAL_press(demoFigure, 'demoPanels_faster');
state = getappdata(demoFigure, 'demoPanelsState');
assert(state.IsPlaying && abs(state.PlaySpeed-1/3) < 1E-12);
% A speed off the ladder (as a test's 1000) moves to the nearest rung
demoFigure = fcn_VSkel_demoPanels(panels, PlaySpeed=1000, AutoPlay=false, WaitAtEnd=false, FigNum=figNum);
fcn_INTERNAL_press(demoFigure, 'demoPanels_slower');
state = getappdata(demoFigure, 'demoPanelsState');
assert(4==state.PlaySpeed);

% Make sure plot opened up
assert(~isempty(findobj(demoFigure,'Type','axes')));

%% TEST case: Tiles a step makes are cleared before the next step
figNum = 20009;
titleString = sprintf('TEST case: Tiles a step makes are cleared before the next step');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter);
% Panel 2 draws its steps as two tiles, hiding the main axes
panels(2).DrawFcn = @(axesHandle, stepIndex) fcn_INTERNAL_drawTiles(axesHandle, stepIndex);
demoFigure = fcn_VSkel_demoPanels(panels, StartPanel=2, AutoPlay=false, WaitAtEnd=false, FigNum=figNum);
state = getappdata(demoFigure, 'demoPanelsState');
mainAxes = state.Axes;
assert(2==numel(findall(demoFigure,'Type','axes','Tag','demoPanels_tile')));
assert(strcmp(get(mainAxes,'Visible'),'off'));
% The next step of the same panel: still two tiles, not four
fcn_INTERNAL_press(demoFigure, 'demoPanels_nextStep');
assert(2==numel(findall(demoFigure,'Type','axes','Tag','demoPanels_tile')));
% The next panel draws into the main axes: no tiles, main axes shown
fcn_INTERNAL_press(demoFigure, 'demoPanels_nextPanel');
assert(isempty(findall(demoFigure,'Type','axes','Tag','demoPanels_tile')));
assert(strcmp(get(mainAxes,'Visible'),'on'));
assert(~isempty(get(mainAxes,'Children')));

% Make sure plot opened up
assert(~isempty(findobj(demoFigure,'Type','axes')));

%% TEST case: More wrong panels and options are errors
% (VertexSkeleton W014: the checks no case reached)
figNum = 20010;
titleString = sprintf('TEST case: More wrong panels and options are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

drawCounter = containers.Map('KeyType','char','ValueType','double');
goodPanels = fcn_INTERNAL_threePanels(drawCounter);
badCases = {
    {fcn_INTERNAL_setField(goodPanels,2,'Lines','Panel two')}, 'VSkel:demoPanels:badPanels';  % Lines not a cell array
    {goodPanels, 'Goal', 5},                                    'VSkel:demoPanels:badOption';  % Goal not text
    {goodPanels, 'WaitAtEnd', [true true]},                     'VSkel:demoPanels:badOption'}; % not one true or false
for ith_case = 1:size(badCases,1)
    flag_errored = false;
    try
        fcn_VSkel_demoPanels(badCases{ith_case,1}{:}, 'AutoPlay', false, 'FigNum', figNum);
    catch ME
        flag_errored = true;
        assert(strcmp(ME.identifier, badCases{ith_case,2}));
    end
    assert(flag_errored);
end
close all;

% Make sure plot did NOT stay open
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A hidden figure does not wait; a key after closing does nothing
% WaitAtEnd is true by default, but with no one to press the buttons (a
% hidden figure) the function returns once paused. A key press that comes
% after the figure is closed is ignored (VertexSkeleton W014)
figNum = 20011;
titleString = sprintf('TEST case: A hidden figure does not wait; a key after closing does nothing');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter);
hiddenFigure = figure('Visible','off','Tag','test_demoPanels_hidden');
demoFigure = fcn_VSkel_demoPanels(panels, FigureTag='test_demoPanels_hidden', AutoPlay=false);
assert(demoFigure==hiddenFigure);
state = getappdata(demoFigure, 'demoPanelsState');
assert(1==state.Panel && 1==state.Step && ~state.IsPlaying);

% The key handler, kept, then called after the figure is closed
keyFcn = get(demoFigure, 'WindowKeyPressFcn');
close(demoFigure);
keyFcn(demoFigure, struct('Key','rightarrow'));
assert(~ishghandle(demoFigure));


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
% This function exists to show a figure, so it always makes one: an empty
% FigNum means "the figure with this Tag"
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);

drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter);
demoFigure = fcn_VSkel_demoPanels(panels, FigureTag='test_demoPanels_fast', PlaySpeed=1000, WaitAtEnd=false, FigNum=[]);
assert(strcmp(get(demoFigure,'Tag'),'test_demoPanels_fast'));
close(demoFigure);

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);

% FigNum=-1 skips the input checks; the panels are still shown
drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter);
demoFigure = fcn_VSkel_demoPanels(panels, FigureTag='test_demoPanels_fast', PlaySpeed=1000, WaitAtEnd=false, FigNum=-1);
state = getappdata(demoFigure, 'demoPanelsState');
assert(3==state.Panel && 2==state.Step);
close(demoFigure);

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);

Niterations = 5;
drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter);

normalTimer = tic;
for ith_test = 1:Niterations
    fcn_VSkel_demoPanels(panels, FigureTag='test_demoPanels_speed', PlaySpeed=1000, WaitAtEnd=false, FigNum=[]);
end
slow_method = toc(normalTimer);

fastTimer = tic;
for ith_test = 1:Niterations
    fcn_VSkel_demoPanels(panels, FigureTag='test_demoPanels_speed', PlaySpeed=1000, WaitAtEnd=false, FigNum=-1);
end
fast_method = toc(fastTimer);
close(findobj(groot,'Type','figure','Tag','test_demoPanels_speed'));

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

    %% Fails because a panel has no DrawFcn
    badPanels.Lines = {'no drawing function'};
    badPanels.Nsteps = 1;
    badPanels.Seconds = 1;
    fcn_VSkel_demoPanels(badPanels);

    %% Fails because StartPanel is past the last panel
    goodPanels.Lines = {'one panel'};
    goodPanels.Nsteps = 1;
    goodPanels.Seconds = 1;
    goodPanels.DrawFcn = @(axesHandle, stepIndex) {};
    fcn_VSkel_demoPanels(goodPanels, StartPanel=2);

    %% Fails because the option name is misspelled
    fcn_VSkel_demoPanels(goodPanels, Start=1);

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

%% fcn_INTERNAL_drawSquare
function stepLines = fcn_INTERNAL_drawSquare(axesHandle, cut)
% A 1 x 1 square with every wall moved in by cut, and the original square
% in gray
plot(axesHandle, [0 1 1 0 0], [0 0 1 1 0], '-', 'Color', [0.7 0.7 0.7]);
fill(axesHandle, cut + (1-2*cut)*[0 1 1 0], cut + (1-2*cut)*[0 0 1 1], [0.7 0.82 0.95]);
axis(axesHandle, 'equal');
axis(axesHandle, [-0.1 1.1 -0.1 1.1]);
stepLines = {sprintf('Cut %.2f', cut)};
end % Ends fcn_INTERNAL_drawSquare

%% fcn_INTERNAL_threePanels
function panels = fcn_INTERNAL_threePanels(drawCounter)
% Three panels of 1, 4 and 2 steps. Each draw adds 1 to drawCounter (a
% containers.Map, so the count is kept between calls) under the panel's
% number, draws one line, and returns one step line.
stepCounts = [1 4 2];
panelNames = {'Panel one','Panel two','Panel three'};
for ith_panel = 1:3
    panels(ith_panel).Lines = panelNames(ith_panel); %#ok<AGROW>
    panels(ith_panel).Nsteps = stepCounts(ith_panel); %#ok<AGROW>
    panels(ith_panel).Seconds = 0.5; %#ok<AGROW>
    panels(ith_panel).DrawFcn = @(axesHandle, stepIndex) fcn_INTERNAL_drawCounted(axesHandle, stepIndex, ith_panel, drawCounter); %#ok<AGROW>
end
end % Ends fcn_INTERNAL_threePanels

%% fcn_INTERNAL_drawCounted
function stepLines = fcn_INTERNAL_drawCounted(axesHandle, stepIndex, panelIndex, drawCounter)
% Counts the draw, draws one line with stepIndex points, says what it drew
panelKey = sprintf('%.0f', panelIndex);
if isKey(drawCounter, panelKey)
    drawCounter(panelKey) = drawCounter(panelKey) + 1;
else
    drawCounter(panelKey) = 1;
end
plot(axesHandle, 1:stepIndex+1, panelIndex*ones(1,stepIndex+1), '.-');
stepLines = {sprintf('drawn: panel %.0f, step %.0f', panelIndex, stepIndex)};
end % Ends fcn_INTERNAL_drawCounted

%% fcn_INTERNAL_drawTiles
function stepLines = fcn_INTERNAL_drawTiles(axesHandle, stepIndex)
% Hides the main axes and draws two tiles side by side in its place, each
% tagged 'demoPanels_tile' so the navigator clears them
set(axesHandle, 'Visible', 'off');
demoFigure = ancestor(axesHandle, 'figure');
mainPosition = get(axesHandle, 'Position');
for ith_tile = 1:2
	tilePosition = [mainPosition(1) + (ith_tile-1)*mainPosition(3)/2, mainPosition(2), 0.45*mainPosition(3), mainPosition(4)];
	tileAxes = axes(demoFigure, 'Units', 'normalized', 'Position', tilePosition, 'Tag', 'demoPanels_tile');
	hold(tileAxes, 'on'); % without hold, plot resets the axes and its Tag
	plot(tileAxes, 1:stepIndex+1, ith_tile*ones(1,stepIndex+1), '.-');
end
stepLines = {sprintf('drawn: two tiles, step %.0f', stepIndex)};
end % Ends fcn_INTERNAL_drawTiles

%% fcn_INTERNAL_press
function fcn_INTERNAL_press(demoFigure, buttonTag)
% Presses a button by calling its callback, as a click would
buttonHandle = findobj(demoFigure, 'Tag', buttonTag);
buttonCallback = get(buttonHandle, 'Callback');
buttonCallback(buttonHandle, []);
end % Ends fcn_INTERNAL_press

%% fcn_INTERNAL_where
function panelAndStep = fcn_INTERNAL_where(demoFigure)
% The panel and step shown, as [panel step]
state = getappdata(demoFigure, 'demoPanelsState');
panelAndStep = [state.Panel state.Step];
end % Ends fcn_INTERNAL_where

%% fcn_INTERNAL_setField
function panels = fcn_INTERNAL_setField(panels, panelIndex, fieldName, newValue)
% A copy of the panels with one field of one panel changed
panels(panelIndex).(fieldName) = newValue;
end % Ends fcn_INTERNAL_setField
