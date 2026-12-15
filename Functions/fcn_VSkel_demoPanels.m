function demoFigure = fcn_VSkel_demoPanels(panels, options)
% fcn_VSkel_demoPanels
% Shows a demo as a list of panels in one figure, with buttons along the
% bottom to go back and forward through them. A panel is one step of the
% demo's story (the goal, the setup, step 1, ...); it may have several
% steps of its own (the frames of an animation). Each panel is drawn from
% scratch by its own drawing function, so any panel, at any step, can be
% shown again. Two lines of text across the top of the figure give the
% demo's goal with "Panel 3 of 9, step 7 of 52" (bold), then the panel's
% narration (wrapped to the figure's width), so a screenshot, or a
% sentence in an explanation file, can name the exact place.
%
% The demo starts playing: it moves on by itself, showing each step for
% the time the panel asks for. The buttons, left to right:
%      |<< panel|  |< step|  |slower|  |Play / Pause|  |faster|  |step >|  |panel >>|
% Any click on an arrow pauses the playing; Play goes on from where the
% reader is. Slower and faster change the playing speed (x0.25 to x4,
% shown beside the buttons) without pausing. The keyboard does the same:
% left and right arrows step, up and down arrows (or page up and page
% down) change panel, the space bar plays or pauses, minus and plus play
% slower and faster. At the end it waits until the figure is closed.
%
% In a hidden run (MATLAB started with -batch, or a hidden figure) it
% plays every panel through once, leaves the figure open, and returns.
%
% FORMAT:
%
%       demoFigure = fcn_VSkel_demoPanels(panels, ...
%           (Goal=goal), (FigureTag=figureTag), (StartPanel=startPanel), ...
%           (AutoPlay=autoPlay), (PlaySpeed=playSpeed), (WaitAtEnd=waitAtEnd), ...
%           (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      input, in any order. Any option not given takes its default.
%
% INPUTS:
%
%      panels: a structure array, one element per panel, in order, with the
%      fields
%         Lines    - the panel's narration: a cell array of lines of text,
%                    shown at the top of the figure under the goal
%         Nsteps   - how many steps the panel has: 1 for a still picture,
%                    one per frame for an animation
%         Seconds  - how long each step is shown while playing: one number
%                    for every step, or one per step (Nsteps of them)
%         DrawFcn  - a function handle, called as
%                       stepLines = DrawFcn(axesHandle, stepIndex)
%                    It draws the panel at that step into axesHandle,
%                    which has been cleared (all its children deleted, no
%                    legend, no colour bar) and has "hold on". It sets its
%                    own axis limits. It returns a cell array of extra
%                    narration lines for that step ({} for none), for
%                    example {'Now at cut 0.50 m'}, shown under the
%                    panel's Lines.
%                    A step that needs several plots side by side (tiles)
%                    may hide axesHandle and make its own axes in the
%                    figure, ancestor(axesHandle,'figure'), each with the
%                    Tag 'demoPanels_tile'. Before the next step is drawn,
%                    every axes with that Tag is deleted and axesHandle is
%                    shown again. Put each tile on "hold on" before
%                    plotting into it: a plot into axes without hold
%                    resets them, Tag included, and the tile then stays.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      Goal: the demo's goal, the first (bold) line at the top of the
%      figure, before the panel and step count. Default is '' (the count
%      only).
%
%      FigureTag: the Tag of the demo's figure. If a figure with this Tag
%      is open, it is reused (cleared); otherwise a new one is made.
%      Default is 'fcn_VSkel_demoPanels'.
%
%      StartPanel: the panel to open at. Default is 1. (A demo script can
%      pass on a variable demoStartPanel the reader has set, so that an
%      explanation file can say "panel 4".)
%
%      AutoPlay: true to start playing, false to open paused at the first
%      step of StartPanel. Default is true.
%
%      PlaySpeed: how much faster than the panels' Seconds to play: 2
%      halves every pause, 1000 plays with almost no pause (for tests).
%      Default is 1. The slower and faster buttons move it along the
%      ladder 0.25, 0.33, 0.5, 0.67, 1, 1.5, 2, 3, 4.
%
%      WaitAtEnd: true to wait, after playing, until the reader closes the
%      figure (the reader can still step back and forward meanwhile);
%      false to return once playing stops. In a hidden run it never waits.
%      Default is true.
%
%      FigNum: a figure number to use instead of the figure found by
%      FigureTag. Default is [] (use FigureTag). If set to -1, skips any
%      input checking or debugging (the panels are still shown, which is
%      what this function is for).
%
% OUTPUTS:
%
%      demoFigure: the handle of the demo's figure. While it is open, its
%      application data 'demoPanelsState' holds the panel and step shown
%      (fields Panel, Step, IsPlaying, PlaySpeed); the buttons have the Tags
%      'demoPanels_previousPanel', 'demoPanels_previousStep',
%      'demoPanels_slower', 'demoPanels_play', 'demoPanels_faster',
%      'demoPanels_nextStep', 'demoPanels_nextPanel',
%      the panel-and-step text beside them the Tag 'demoPanels_label',
%      and the two text boxes at the top (annotations, found with
%      findall) the Tags 'demoPanels_goal' and 'demoPanels_narration', so
%      a test can press the buttons and read the result.
%
% DEPENDENCIES:
%
%      (none outside base MATLAB)
%
% EXAMPLES:
%
%       % A one-panel demo: a square that shrinks in 10 steps, half a
%       % second each. drawSquare is your own function: drawSquare(ax, k)
%       % draws the square at step k into the axes ax and returns {}.
%       panels.Lines = {'A square shrinking'};
%       panels.Nsteps = 10;
%       panels.Seconds = 0.5;
%       panels.DrawFcn = @(ax, k) drawSquare(ax, k);
%       fcn_VSkel_demoPanels(panels, Goal='Demo: a square');
%
%       See the script:
%       script_test_fcn_VSkel_demoPanels for a full test suite, and the
%       menu demos in DemoScripts (script_demo_VSkel_holes, for example).
%
% This function was written on 2026_12_14 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - wrote the code: back and forward buttons, play and pause, and a panel
%   % and step count for the menu demos (Sean's review of the demos,
%   % VertexSkeleton W024, Q041 A)
% - slower and faster buttons on either side of Play, with the speed
%   % shown in the label; minus and plus keys do the same (Sean's review
%   % of the pilot, T005, D027)
% - tiles: axes a step makes with the Tag 'demoPanels_tile' are deleted
%   % before the next step, and the main axes shown again (demo 8's
%   % picture summary, VertexSkeleton W025, D039)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - IVSG function template v1.1 line; every plotting call already took the
%   % figure or axes handle, so nothing else changed (VertexSkeleton W030,
%   % Q090 A)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TO-DO lists the lines no test runs (coverage, VertexSkeleton W014); no code changed

% TO-DO:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu
% - offer it to DebugTools/Templates for every IVSG repo's demos, once
%   % Sean likes it (Q041 A)
% - Not run by any test (coverage 2026-12-15, W014): lines 202-204, 367 (debug printing), 327 (the reader closes the figure while a step plays) and 349 (waiting for the reader's button): both need a person; left as they are


% Declare the inputs. This block only names the inputs and sets the
% option defaults: it has no class, size, or validator checks, so it
% adds little time to each call. The real input checks are in the
% gated section below, which can be skipped with FigNum=-1 or with
% the MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS environment variable.
arguments
    panels
    options.Goal = ''                         % First title line: the demo's goal
    options.FigureTag = 'fcn_VSkel_demoPanels' % Tag of the demo's figure
    options.StartPanel = 1                    % Panel to open at
    options.AutoPlay = true                   % Start playing
    options.PlaySpeed = 1                     % How much faster than Seconds to play
    options.WaitAtEnd = true                  % Wait for the reader to close the figure
    options.FigNum = []                       % Figure to use; [] by tag, -1 for fast mode
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the FigNum option is given
% a value of -1, which is not a valid figure number.
flag_max_speed = 0; % The default. This runs code with all error checking
if isequal(options.FigNum,-1)
    flag_do_debug = 0; % Flag to plot the results for debugging
    flag_check_inputs = 0; % Flag to perform input checking
    flag_max_speed = 1;
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; % Flag to plot the results for debugging
    flag_check_inputs = 1; % Flag to perform input checking
    MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS");
    MATLABFLAG_VSKEL_FLAG_DO_DEBUG = getenv("MATLABFLAG_VSKEL_FLAG_DO_DEBUG");
    if ~isempty(MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VSKEL_FLAG_DO_DEBUG)
        flag_do_debug = str2double(MATLABFLAG_VSKEL_FLAG_DO_DEBUG);
        flag_check_inputs  = str2double(MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS);
    end
end

% flag_do_debug = 1;

if flag_do_debug % If debugging is on, print on entry/exit to the function
    st = dbstack; %#ok<*UNRCH>
    fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
    debug_figNum = 999978; %#ok<NASGU>
else
    debug_figNum = []; %#ok<NASGU>
end

%% check input arguments?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                   _
%  |_   _|                 | |
%    | |  _ __  _ __  _   _| |_ ___
%    | | | '_ \| '_ \| | | | __/ __|
%   _| |_| | | | |_) | |_| | |_\__ \
%  |_____|_| |_| .__/ \__,_|\__|___/
%              | |
%              |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if 0==flag_max_speed
    if flag_check_inputs
        % The number of inputs and the option names are checked by the
        % arguments block above

        % Check the panels: a non-empty structure array with the four fields
        if ~isstruct(panels) || isempty(panels) || ~all(isfield(panels,{'Lines','Nsteps','Seconds','DrawFcn'}))
            error('VSkel:demoPanels:badPanels','panels must be a structure array with the fields Lines, Nsteps, Seconds and DrawFcn.');
        end
        for ith_panel = 1:numel(panels)
            thisPanel = panels(ith_panel);
            if ~iscell(thisPanel.Lines)
                error('VSkel:demoPanels:badPanels','panels(%.0f).Lines must be a cell array of lines of text.', ith_panel);
            end
            if ~isnumeric(thisPanel.Nsteps) || ~isscalar(thisPanel.Nsteps) || thisPanel.Nsteps<1 || thisPanel.Nsteps~=round(thisPanel.Nsteps)
                error('VSkel:demoPanels:badPanels','panels(%.0f).Nsteps must be a whole number, 1 or more.', ith_panel);
            end
            if ~isnumeric(thisPanel.Seconds) || any(thisPanel.Seconds<0) || ~(isscalar(thisPanel.Seconds) || numel(thisPanel.Seconds)==thisPanel.Nsteps)
                error('VSkel:demoPanels:badPanels','panels(%.0f).Seconds must be one number, 0 or more, or one per step.', ith_panel);
            end
            if ~isa(thisPanel.DrawFcn,'function_handle')
                error('VSkel:demoPanels:badPanels','panels(%.0f).DrawFcn must be a function handle.', ith_panel);
            end
        end

        % Check the options
        if ~(ischar(options.Goal) || isstring(options.Goal) || iscell(options.Goal))
            error('VSkel:demoPanels:badOption','The Goal option must be text.');
        end
        if ~isnumeric(options.StartPanel) || ~isscalar(options.StartPanel) || options.StartPanel<1 || options.StartPanel>numel(panels) || options.StartPanel~=round(options.StartPanel)
            error('VSkel:demoPanels:badOption','The StartPanel option must be a whole number from 1 to %.0f (the number of panels).', numel(panels));
        end
        if ~isnumeric(options.PlaySpeed) || ~isscalar(options.PlaySpeed) || options.PlaySpeed<=0
            error('VSkel:demoPanels:badOption','The PlaySpeed option must be one number above 0.');
        end
        if ~isscalar(options.AutoPlay) || ~isscalar(options.WaitAtEnd)
            error('VSkel:demoPanels:badOption','The AutoPlay and WaitAtEnd options must each be true or false.');
        end
    end
end

%% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% The figure: by number if given, else the one with this demo's Tag
if ~isempty(options.FigNum) && ~isequal(options.FigNum,-1)
    demoFigure = figure(options.FigNum);
    set(demoFigure,'Tag',options.FigureTag);
else
    demoFigure = findobj(groot, 'Type', 'figure', 'Tag', options.FigureTag);
    if isempty(demoFigure)
        demoFigure = figure('Tag', options.FigureTag);
    else
        demoFigure = demoFigure(1);
        if strcmp(demoFigure.Visible, 'on')
            figure(demoFigure); % bring it to the front
        end
    end
end
clf(demoFigure);
goalText = char(strjoin(cellstr(options.Goal), ' '));
set(demoFigure, 'Name', goalText, 'NumberTitle', 'off');

% Is anyone there to press the buttons? Not under -batch, nor with a
% hidden figure
flagHidden = batchStartupOptionUsed || strcmp(demoFigure.Visible, 'off');

% The axes, leaving room at the top for the goal and the narration, and
% at the bottom for the buttons
demoAxes = axes(demoFigure, 'Units', 'normalized', 'OuterPosition', [0 0.08 1 0.72]);

% The buttons and the label along the bottom, the text boxes at the top
fcn_INTERNAL_makeControls(demoFigure);

% Everything the callbacks need lives in the figure's application data
state.Panels = panels;
state.Goal = goalText;
state.Axes = demoAxes;
state.Panel = options.StartPanel;
state.Step = 1;
state.IsPlaying = logical(options.AutoPlay);
state.PlaySpeed = options.PlaySpeed;
state.ChangeCount = 0; % goes up whenever a button moves the reader
setappdata(demoFigure, 'demoPanelsState', state);
set(demoFigure, 'WindowKeyPressFcn', @(figureHandle, keyEvent) fcn_INTERNAL_keyPressed(figureHandle, keyEvent));

fcn_INTERNAL_render(demoFigure);

% Play, and wait: the loop ends when the figure is closed, or when
% playing stops and there is no reason to wait
while ishghandle(demoFigure)
    state = getappdata(demoFigure, 'demoPanelsState');
    if state.IsPlaying
        % Show this step for its time, then move on, unless a button
        % moved the reader meanwhile (then the button has drawn already)
        countBefore = state.ChangeCount;
        pause(fcn_INTERNAL_secondsOf(state.Panels(state.Panel), state.Step)/state.PlaySpeed);
        if ~ishghandle(demoFigure)
            break
        end
        state = getappdata(demoFigure, 'demoPanelsState');
        if state.IsPlaying && state.ChangeCount==countBefore
            [nextPanel, nextStep, flagPastEnd] = fcn_INTERNAL_stepForward(state.Panels, state.Panel, state.Step);
            if flagPastEnd
                state.IsPlaying = false;
                setappdata(demoFigure, 'demoPanelsState', state);
                fcn_INTERNAL_updateControls(demoFigure);
            else
                state.Panel = nextPanel;
                state.Step = nextStep;
                setappdata(demoFigure, 'demoPanelsState', state);
                fcn_INTERNAL_render(demoFigure);
            end
        end
    else
        if flagHidden || ~options.WaitAtEnd
            break
        end
        % Paused or finished: wait for a button (Play wakes this up) or
        % for the figure to be closed
        uiwait(demoFigure);
    end
end

%% Plot the results (for debugging)?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____       _
%  |  __ \     | |
%  | |  | | ___| |__  _   _  __ _
%  | |  | |/ _ \ '_ \| | | |/ _` |
%  | |__| |  __/ |_) | |_| | (_| |
%  |_____/ \___|_.__/ \__,_|\__, |
%                            __/ |
%                           |___/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Nothing more to plot: the panels are the plot

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function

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

%% fcn_INTERNAL_makeControls
function fcn_INTERNAL_makeControls(demoFigure)
% The seven buttons and the panel-and-step label, along the bottom of the
% figure (normalized units, so they follow the figure's size). The two
% speed buttons, either side of Play, are narrower.
buttonSpecs = {
    'demoPanels_previousPanel', '<< panel', 'Go to the previous panel (up arrow)',          'previousPanel', 0.09;
    'demoPanels_previousStep',  '< step',   'Go back one step (left arrow)',                'previousStep',  0.09;
    'demoPanels_slower',        'slower',   'Play slower (minus key)',                      'slower',        0.06;
    'demoPanels_play',          'Pause',    'Play or pause (space bar)',                    'play',          0.09;
    'demoPanels_faster',        'faster',   'Play faster (plus key)',                       'faster',        0.06;
    'demoPanels_nextStep',      'step >',   'Go forward one step (right arrow)',            'nextStep',      0.09;
    'demoPanels_nextPanel',     'panel >>', 'Go to the next panel (down arrow)',            'nextPanel',     0.09};
buttonLeft = 0.02;
for ith_button = 1:size(buttonSpecs,1)
    thisAction = buttonSpecs{ith_button,4};
    buttonWidth = buttonSpecs{ith_button,5};
    uicontrol(demoFigure, 'Style', 'pushbutton', 'Units', 'normalized', ...
        'Position', [buttonLeft 0.015 buttonWidth 0.05], ...
        'String', buttonSpecs{ith_button,2}, 'Tag', buttonSpecs{ith_button,1}, ...
        'TooltipString', buttonSpecs{ith_button,3}, 'FontSize', 10, ...
        'Callback', @(buttonHandle, ~) fcn_INTERNAL_act(ancestor(buttonHandle,'figure'), thisAction));
    buttonLeft = buttonLeft + buttonWidth + 0.008;
end
uicontrol(demoFigure, 'Style', 'text', 'Units', 'normalized', ...
    'Position', [buttonLeft+0.005 0.015 0.99-buttonLeft-0.005 0.045], 'String', '', 'Tag', 'demoPanels_label', ...
    'HorizontalAlignment', 'left', 'FontSize', 11, 'BackgroundColor', get(demoFigure,'Color'));
% The goal (bold, one line) and the narration (wrapped to the figure's
% width) across the top. They are text boxes, not the axes' title, so a
% long line never runs into the plot, and they are kept when the figure is
% saved as a picture (the buttons are not).
annotation(demoFigure, 'textbox', [0.01 0.935 0.98 0.06], 'String', '', 'Tag', 'demoPanels_goal', ...
    'FontWeight', 'bold', 'FontSize', 11, 'EdgeColor', 'none', 'Interpreter', 'none', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'FitBoxToText', 'off');
annotation(demoFigure, 'textbox', [0.01 0.80 0.98 0.135], 'String', '', 'Tag', 'demoPanels_narration', ...
    'FontSize', 10.5, 'EdgeColor', 'none', 'Interpreter', 'none', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FitBoxToText', 'off');
end % Ends fcn_INTERNAL_makeControls

%% fcn_INTERNAL_act
function fcn_INTERNAL_act(demoFigure, action)
% What a button (or its key) does. Any move pauses the playing; Play
% toggles it. The moved-to step is drawn at once.
if ~ishghandle(demoFigure)
    return
end
state = getappdata(demoFigure, 'demoPanelsState');
% Slower and faster change only the speed: no pause, no redraw, and the
% step being shown keeps going (the new speed counts from the next step)
if any(strcmp(action, {'slower','faster'}))
    state.PlaySpeed = fcn_INTERNAL_nextSpeed(state.PlaySpeed, action);
    setappdata(demoFigure, 'demoPanelsState', state);
    fcn_INTERNAL_updateControls(demoFigure);
    return
end
switch action
    case 'play'
        state.IsPlaying = ~state.IsPlaying;
        if state.IsPlaying
            % Playing from the very end starts again at the first panel
            [~, ~, flagPastEnd] = fcn_INTERNAL_stepForward(state.Panels, state.Panel, state.Step);
            if flagPastEnd
                state.Panel = 1;
                state.Step = 1;
            end
        end
    case 'previousPanel'
        state.IsPlaying = false;
        state.Panel = max(state.Panel-1, 1);
        state.Step = 1;
    case 'nextPanel'
        state.IsPlaying = false;
        state.Panel = min(state.Panel+1, numel(state.Panels));
        state.Step = 1;
    case 'previousStep'
        state.IsPlaying = false;
        if state.Step > 1
            state.Step = state.Step - 1;
        elseif state.Panel > 1
            state.Panel = state.Panel - 1;
            state.Step = state.Panels(state.Panel).Nsteps;
        end
    case 'nextStep'
        state.IsPlaying = false;
        [nextPanel, nextStep, flagPastEnd] = fcn_INTERNAL_stepForward(state.Panels, state.Panel, state.Step);
        if ~flagPastEnd
            state.Panel = nextPanel;
            state.Step = nextStep;
        end
end
state.ChangeCount = state.ChangeCount + 1;
setappdata(demoFigure, 'demoPanelsState', state);
fcn_INTERNAL_render(demoFigure);
% Wake the main loop if it is waiting, so that Play takes effect
uiresume(demoFigure);
end % Ends fcn_INTERNAL_act

%% fcn_INTERNAL_keyPressed
function fcn_INTERNAL_keyPressed(demoFigure, keyEvent)
% The keyboard does what the buttons do. Minus and plus are read from the
% typed character, so the number pad's keys work too ('=' is the plus
% key without shift).
try
    typedCharacter = keyEvent.Character;
catch
    typedCharacter = ''; % a key event made by a test may have no Character
end
if any(strcmp(typedCharacter, {'-','_'}))
    fcn_INTERNAL_act(demoFigure, 'slower');
    return
elseif any(strcmp(typedCharacter, {'+','='}))
    fcn_INTERNAL_act(demoFigure, 'faster');
    return
end
switch keyEvent.Key
    case 'leftarrow'
        fcn_INTERNAL_act(demoFigure, 'previousStep');
    case 'rightarrow'
        fcn_INTERNAL_act(demoFigure, 'nextStep');
    case {'uparrow','pageup'}
        fcn_INTERNAL_act(demoFigure, 'previousPanel');
    case {'downarrow','pagedown'}
        fcn_INTERNAL_act(demoFigure, 'nextPanel');
    case 'space'
        fcn_INTERNAL_act(demoFigure, 'play');
end
end % Ends fcn_INTERNAL_keyPressed

%% fcn_INTERNAL_stepForward
function [nextPanel, nextStep, flagPastEnd] = fcn_INTERNAL_stepForward(panels, thisPanel, thisStep)
% The step after this one: the next step of this panel, or the first step
% of the next panel; flagPastEnd is true if this is the last step of all
nextPanel = thisPanel;
nextStep = thisStep + 1;
flagPastEnd = false;
if nextStep > panels(thisPanel).Nsteps
    nextPanel = thisPanel + 1;
    nextStep = 1;
    if nextPanel > numel(panels)
        nextPanel = thisPanel;
        nextStep = thisStep;
        flagPastEnd = true;
    end
end
end % Ends fcn_INTERNAL_stepForward

%% fcn_INTERNAL_nextSpeed
function newSpeed = fcn_INTERNAL_nextSpeed(oldSpeed, action)
% The next speed along the ladder, slower or faster. A speed off the
% ladder (a test's 1000) moves to the nearest rung in that direction;
% at either end it stays.
speedLadder = [0.25 1/3 0.5 2/3 1 1.5 2 3 4];
tolerance = 1E-6;
if strcmp(action, 'faster')
    nextRung = find(speedLadder > oldSpeed + tolerance, 1, 'first');
else
    nextRung = find(speedLadder < oldSpeed - tolerance, 1, 'last');
end
if isempty(nextRung)
    newSpeed = oldSpeed;
else
    newSpeed = speedLadder(nextRung);
end
end % Ends fcn_INTERNAL_nextSpeed

%% fcn_INTERNAL_secondsOf
function seconds = fcn_INTERNAL_secondsOf(thisPanel, thisStep)
% How long a step is shown while playing
if isscalar(thisPanel.Seconds)
    seconds = thisPanel.Seconds;
else
    seconds = thisPanel.Seconds(thisStep);
end
end % Ends fcn_INTERNAL_secondsOf

%% fcn_INTERNAL_render
function fcn_INTERNAL_render(demoFigure)
% Draws the panel and step the state names, from scratch: clears the
% axes, calls the panel's drawing function, then writes the goal, the
% narration and the label, and sets the Play button's text
state = getappdata(demoFigure, 'demoPanelsState');
demoAxes = state.Axes;
% Tiles an earlier step made go, and the main axes come back
delete(findall(demoFigure, 'Type', 'axes', 'Tag', 'demoPanels_tile'));
set(demoAxes, 'Visible', 'on');
delete(allchild(demoAxes));
legend(demoAxes, 'off');
colorbar(demoAxes, 'off');
hold(demoAxes, 'on');
thisPanel = state.Panels(state.Panel);
stepLines = thisPanel.DrawFcn(demoAxes, state.Step);
countText = sprintf('Panel %.0f of %.0f, step %.0f of %.0f', state.Panel, numel(state.Panels), state.Step, thisPanel.Nsteps);
if isempty(state.Goal)
    goalLine = countText;
else
    goalLine = sprintf('%s   [%s]', state.Goal, countText);
end
set(findall(demoFigure, 'Tag', 'demoPanels_goal'), 'String', goalLine);
set(findall(demoFigure, 'Tag', 'demoPanels_narration'), 'String', [thisPanel.Lines(:); stepLines(:)]);
title(demoAxes, '');
fcn_INTERNAL_updateControls(demoFigure);
drawnow;
end % Ends fcn_INTERNAL_render

%% fcn_INTERNAL_updateControls
function fcn_INTERNAL_updateControls(demoFigure)
% The label gives the panel and step; the Play button says what a click
% will do
state = getappdata(demoFigure, 'demoPanelsState');
labelHandle = findobj(demoFigure, 'Tag', 'demoPanels_label');
playHandle = findobj(demoFigure, 'Tag', 'demoPanels_play');
countText = sprintf('Panel %.0f of %.0f, step %.0f of %.0f, speed x%.2g', state.Panel, numel(state.Panels), state.Step, state.Panels(state.Panel).Nsteps, state.PlaySpeed);
if state.IsPlaying
    set(playHandle, 'String', 'Pause');
    set(labelHandle, 'String', [countText '  (playing)']);
else
    set(playHandle, 'String', 'Play');
    set(labelHandle, 'String', [countText '  (paused; arrow keys work too)']);
end
end % Ends fcn_INTERNAL_updateControls
