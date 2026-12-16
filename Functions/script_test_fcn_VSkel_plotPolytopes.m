% script_test_fcn_VSkel_plotPolytopes.m
% tests fcn_VSkel_plotPolytopes.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2021_06_07 by Sean Brennan
% - first written by S. Brennan.
%
% 2023_02_22 by Sean Brennan
% - better examples
%
% 2025_04_29 by Sean Brennan
% - copied test script out of MapGen and into VSkel
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - moved to test script template v1.2 (VertexSkeleton W003, D019): DEMO,
%   % TEST, FAST, BUG and fail sections; 5-digit figure numbers; plots
%   % checked in the case's own figure, not gcf
%   % * The seven "Basic Examples" (old figures 1001-1007) are DEMO
%   %   % 10001-10007. The "Advanced examples" block, which had no section
%   %   % line of its own (old figures 9001-9004), is TEST case 20001, with
%   %   % figures 20001-20004.
%   % * DEMO 10004 (blank fig_num opens a new figure) checks the figure
%   %   % the function returns, not gcf
%   % * The function only plots, so there are no FAST cases. No fail
%   %   % conditions yet; nothing dropped
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the function takes Name=Value options (VertexSkeleton W006, D020): the
%   % DEMO calls use LineSpec=, LineWidth=, Color=, AxisLimits=,
%   % AxisStyle=, FillInfo= and FigNum=; added TEST case 20005 (the old
%   % positional and new Name=Value calls draw the same plot, with and
%   % without the optional inputs) and TEST case 20006 (an input given both
%   % ways is an error). TEST case 20001 keeps the old form.
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - fast mode (FigNum=-1) now plots into the current figure, and an axes
%   % handle gives back its figure (VertexSkeleton W013): new FAST cases
%   % 80001 (no figure number opens a new figure) and 80002 (fast mode
%   % draws the same plot as normal mode), BUG cases 90001 (both forms of
%   % fast mode run and draw) and 90002 (an axes handle gives back the
%   % figure, and only those axes are drawn into)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST cases for lines no test ran (coverage, VertexSkeleton W014):
%   % 20007 (wrong numbers of inputs are errors) and 20008 (the default
%   % line style and width, and an old-form input of the wrong size is
%   % ignored with a warning)
%
% 2026_12_16 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TEST case 20008 checks its warning with warnings switched off (still
%   % recorded by lastwarn), so it no longer prints (VertexSkeleton W044)

% TO-DO:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu
% - (none)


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
%
% fig = fcn_VSkel_plotPolytopes(polytopes, ...
%     (LineSpec=lineSpec), (LineWidth=lineWidth), (Color=color), ...
%     (AxisLimits=axisLimits), (AxisStyle=axisStyle), ...
%     (FillInfo=fillInfo), (FigNum=figNum))

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: BASIC example
figNum = 10001;
titleString = sprintf('DEMO case: BASIC example');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% One polytope: its corners in order, first corner repeated at the end
clear polytopes;
polytopes(1).vertices = [0 0; 4 2; 2 4; -1 3; -2 1; 0 0];

% The call, exactly as you would type it:
%   polytopes            - the polytopes to plot, defined above
%   LineSpec=line_spec   - the line style, here a solid line
%   LineWidth=line_width - the line width
%   FigNum=figNum        - the figure to plot into
line_spec = '-';
line_width = 3;
fcn_VSkel_plotPolytopes(polytopes, LineSpec=line_spec, LineWidth=line_width, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Make sure plot opened up: this case's figure has axes in it. (Do not
% check gcf: in hidden runs MATLAB can make an earlier figure current.)
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: BASIC example changing LINE COLOR
figNum = 10002;
titleString = sprintf('DEMO case: BASIC example changing LINE COLOR');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear polytopes;
polytopes(1).vertices = [0 0; 4 2; 2 4; -1 3; -2 1; 0 0];

% The Color option is a 1-by-3 vector to specify the RGB plot colors
% [Red Green Blue], where 0 <= Red,Green,Blue <= 1

% The call, exactly as you would type it:
%   polytopes            - the polytopes to plot, defined above
%   LineSpec=line_spec   - the line style, here a solid line
%   LineWidth=line_width - the line width
%   Color=line_color1    - the line color, [Red Green Blue], here dark red
%   FigNum=figNum        - the figure to plot into
line_spec = '-';
line_width = 3;
line_color1 = [0.5 0 0];
fcn_VSkel_plotPolytopes(polytopes, LineSpec=line_spec, LineWidth=line_width, Color=line_color1, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: BASIC example changing line color, changing LINE WIDTH
figNum = 10003;
titleString = sprintf('DEMO case: BASIC example changing line color, changing LINE WIDTH');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear polytopes;
polytopes(1).vertices = [0 0; 4 2; 2 4; -1 3; -2 1; 0 0];

% The call, exactly as you would type it:
%   polytopes            - the polytopes to plot, defined above
%   LineSpec=line_spec   - the line style, here a solid line
%   LineWidth=line_width - the line width, here a wide line
%   FigNum=figNum        - the figure to plot into
line_spec = '-';
line_width = 7;
fcn_VSkel_plotPolytopes(polytopes, LineSpec=line_spec, LineWidth=line_width, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: BASIC example changing line color, OPENING A NEW FIGURE BY ENTERING A BLANK FIG_NUM
% The plot goes to a new figure, so this case's own figure number is not
% drawn into
figNum = 10004;
titleString = sprintf('DEMO case: BASIC example changing line color, OPENING A NEW FIGURE BY ENTERING A BLANK FIG_NUM');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

clear polytopes;
polytopes(1).vertices = [0 0; 4 2; 2 4; -1 3; -2 1; 0 0];

% For automatic testing only: save all the figures that are currently open
oldFigHandles = get(groot, 'Children');

% The call, exactly as you would type it (no FigNum, so it opens a new
% figure):
%   polytopes            - the polytopes to plot, defined above
%   LineSpec=line_spec   - the line style, here a solid line
%   LineWidth=line_width - the line width
% The output, fig1, is the new figure.
line_spec = '-';
line_width = 3;
fig1 = fcn_VSkel_plotPolytopes(polytopes, LineSpec=line_spec, LineWidth=line_width);

sgtitle(fig1, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Make sure plot opened up a NEW figure, with axes in it
assert(~any(oldFigHandles==fig1));
assert(~isempty(findobj(fig1,'Type','axes')));

%% DEMO case: BASIC example changing line color, changing AXIS_LIMITS
figNum = 10005;
titleString = sprintf('DEMO case: BASIC example changing line color, changing AXIS_LIMITS');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear polytopes;
polytopes(1).vertices = [0 0; 4 2; 2 4; -1 3; -2 1; 0 0];

% The call, exactly as you would type it:
%   polytopes              - the polytopes to plot, defined above
%   LineSpec=line_spec     - the line style, here a solid line
%   LineWidth=line_width   - the line width
%   AxisLimits=axis_limits - the axes' limits, [xstart xend ystart yend]
%   FigNum=figNum          - the figure to plot into
line_spec = '-';
line_width = 3;
axis_limits = [0 1 0 1];
fig1 = fcn_VSkel_plotPolytopes(polytopes, LineSpec=line_spec, LineWidth=line_width, AxisLimits=axis_limits, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% The function gives back this case's figure
assert(isequal(fig1, figHandle));

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: BASIC example changing AXIS_STYLE
figNum = 10006;
titleString = sprintf('DEMO case: BASIC example changing AXIS_STYLE');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear polytopes;
polytopes(1).vertices = [0 0; 4 2; 2 4; -1 3; -2 1; 0 0];

% The call, exactly as you would type it:
%   polytopes              - the polytopes to plot, defined above
%   LineSpec=line_spec     - the line style, here a solid line
%   LineWidth=line_width   - the line width
%   AxisLimits=axis_limits - the axes' limits, [xstart xend ystart yend]
%   AxisStyle=axis_style   - the axes' style, such as 'square' or 'equal'
%   FigNum=figNum          - the figure to plot into
line_spec = '-';
line_width = 3;
line_color1 = [0 1 0]; %#ok<NASGU> % Green (not passed in this case)
axis_limits = [-1 10 -1 10];
axis_style = 'square';
fig1 = fcn_VSkel_plotPolytopes(polytopes, LineSpec=line_spec, LineWidth=line_width, AxisLimits=axis_limits, AxisStyle=axis_style, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% The function gives back this case's figure
assert(isequal(fig1, figHandle));

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: BASIC example changing FILL_INFO
figNum = 10007;
titleString = sprintf('DEMO case: BASIC example changing FILL_INFO');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The fill's opacity is taken from each polytope's cost field
clear polytopes;
polytopes(1).vertices = [0 0; 4 2; 2 4; -1 3; -2 1; 0 0];
polytopes(1).cost = 0.4;

% The call, exactly as you would type it:
%   polytopes              - the polytopes to plot, defined above
%   LineSpec=line_spec     - the line style, here a solid line
%   LineWidth=line_width   - the line width
%   AxisLimits=axis_limits - the axes' limits, [xstart xend ystart yend]
%   AxisStyle=axis_style   - the axes' style, such as 'square' or 'equal'
%   FillInfo=fill_info     - [fill on (1) or off (0), Red, Green, Blue, opacity]
%   FigNum=figNum          - the figure to plot into
line_spec = '-';
line_width = 3;
line_color1 = [0 1 0]; %#ok<NASGU> % Green (not passed in this case)
axis_limits = [-10 10 -10 10];
axis_style = 'square';
fill_info = [1 0 0 1 0.5];
fig1 = fcn_VSkel_plotPolytopes(polytopes, LineSpec=line_spec, LineWidth=line_width, AxisLimits=axis_limits, AxisStyle=axis_style, FillInfo=fill_info, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% The function gives back this case's figure
assert(isequal(fig1, figHandle));

% Make sure plot opened up: this case's figure has axes in it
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

%% TEST case: Advanced examples, four styles, then over-plotting
% Four figures (20001-20004), each with a different style, then a second
% set of polytopes plotted over them
figNum = 20001;
titleString = sprintf('TEST case: Advanced examples, four styles, then over-plotting');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
fig_num1 = 20001;
fig_num2 = 20002;
fig_num3 = 20003;
fig_num4 = 20004;
figHandle1 = figure(fig_num1); clf(figHandle1);
figHandle2 = figure(fig_num2); clf(figHandle2);
figHandle3 = figure(fig_num3); clf(figHandle3);
figHandle4 = figure(fig_num4); clf(figHandle4);

load('testData_fcn_VSkel_plotPolytopes.mat','polytopes','polytopes2');

line_style = '-';
line_width = 3;
line_color1 = [0.5 0 0];
line_color2 = [0 0 0.5];
line_color3 = [0 0.5 0];
line_color4 = [0 0 0];
axis_box = [0 1 0 1];
axis_style = 'square';
fill_info = [1 0 0 0 0.5];

fig1 = fcn_VSkel_plotPolytopes(polytopes, fig_num1, line_style, line_width, line_color1, axis_box);
fig2 = fcn_VSkel_plotPolytopes(polytopes, fig_num2, line_style, line_width, line_color2, axis_box);
fig3 = fcn_VSkel_plotPolytopes(polytopes, fig_num3, line_style, line_width, line_color3, axis_box, axis_style);
fig4 = fcn_VSkel_plotPolytopes(polytopes, fig_num4, line_style, line_width, line_color4, axis_box, axis_style, fill_info);

% Make sure plots opened up
allFigHandles = get(groot, 'Children');
assert(any(allFigHandles==fig_num1));
assert(any(allFigHandles==fig_num2));
assert(any(allFigHandles==fig_num3));
assert(any(allFigHandles==fig_num4));

% To show that overplotting works, we redo plotting but with a different
% set of polytopes, on the same figures as before
fcn_VSkel_plotPolytopes(polytopes2,fig1,'r-',2);
fcn_VSkel_plotPolytopes(polytopes2,fig2,'b--',2, axis_box);
fcn_VSkel_plotPolytopes(polytopes2,fig3,'g-',3, axis_box,'square');
fcn_VSkel_plotPolytopes(polytopes2,fig4,'k-',3 ,axis_box,'square',[1 0 0 0 0.5]);

sgtitle(figHandle1, [titleString ' (1 of 4)'], 'Interpreter','none');
sgtitle(figHandle2, [titleString ' (2 of 4)'], 'Interpreter','none');
sgtitle(figHandle3, [titleString ' (3 of 4)'], 'Interpreter','none');
sgtitle(figHandle4, [titleString ' (4 of 4)'], 'Interpreter','none');

%% TEST case: Old positional and new Name=Value calls give the same results
% Each pair of calls draws into the same figure (cleared in between), so
% the figure handles they give back, and everything drawn, must be equal
% (isequaln: the outline's points have NaN gaps between polytopes):
% with only the required inputs, and with every optional input. The old
% form's optional inputs may come in any order. Without a figure number,
% both forms open a new figure.
figNum = 20005;
titleString = sprintf('TEST case: Old positional and new Name=Value calls give the same results');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear polytopes;
polytopes(1).vertices = [0 0; 4 2; 2 4; -1 3; -2 1; 0 0];
polytopes(1).cost = 0.4;
polytopes(2).vertices = [5 0; 7 0; 7 2; 5 2; 5 0];
polytopes(2).cost = 0.8;

% Only LINE_SPEC and LINE_WIDTH
figOld = fcn_VSkel_plotPolytopes(polytopes, figNum, 'r--', 2);
plottedOld = fcn_INTERNAL_plottedData(figOld);
clf(figHandle);
figNew = fcn_VSkel_plotPolytopes(polytopes, LineSpec='r--', LineWidth=2, FigNum=figNum);
plottedNew = fcn_INTERNAL_plottedData(figNew);
assert(isequal(figOld, figNew));
assert(isequaln(plottedOld, plottedNew));
assert(~isempty(plottedNew));

% Every optional input; the old form's optional inputs in a mixed order
clf(figHandle);
figOld = fcn_VSkel_plotPolytopes(polytopes, figNum, '-', 3, 'equal', [1 0 0 1 0.5], [0.5 0 0], [-3 8 -1 5]);
plottedOld = fcn_INTERNAL_plottedData(figOld);
clf(figHandle);
figNew = fcn_VSkel_plotPolytopes(polytopes, LineSpec='-', LineWidth=3, Color=[0.5 0 0], ...
    AxisLimits=[-3 8 -1 5], AxisStyle='equal', FillInfo=[1 0 0 1 0.5], FigNum=figNum);
plottedNew = fcn_INTERNAL_plottedData(figNew);
assert(isequal(figOld, figNew));
assert(isequaln(plottedOld, plottedNew));
assert(numel(plottedNew)==4); % two fills, the outline, and the axes

% The old and the new form mixed: positional inputs, then options
clf(figHandle);
figNew = fcn_VSkel_plotPolytopes(polytopes, figNum, '-', 3, 'equal', FillInfo=[1 0 0 1 0.5], Color=[0.5 0 0], AxisLimits=[-3 8 -1 5]);
plottedNew = fcn_INTERNAL_plottedData(figNew);
assert(isequal(figOld, figNew));
assert(isequaln(plottedOld, plottedNew));

% The option names may be given as text, in any letter case
clf(figHandle);
figNew = fcn_VSkel_plotPolytopes(polytopes, 'linespec', 'r--', 'LINEWIDTH', 2, "FigNum", figNum);
plottedNew = fcn_INTERNAL_plottedData(figNew);
clf(figHandle);
figOld = fcn_VSkel_plotPolytopes(polytopes, figNum, 'r--', 2);
plottedOld = fcn_INTERNAL_plottedData(figOld);
assert(isequal(figOld, figNew));
assert(isequaln(plottedOld, plottedNew));

% Without a figure number: both forms open a new figure, with the same plot
oldFigHandles = get(groot, 'Children');
figOld = fcn_VSkel_plotPolytopes(polytopes, [], 'r--', 2);
figNew = fcn_VSkel_plotPolytopes(polytopes, LineSpec='r--', LineWidth=2);
assert(~any(oldFigHandles==figOld));
assert(~any(oldFigHandles==figNew));
assert(figOld~=figNew);
assert(isequaln(fcn_INTERNAL_plottedData(figOld), fcn_INTERNAL_plottedData(figNew)));
close(figOld);
close(figNew);

sgtitle(figHandle, titleString, 'Interpreter','none');

%% TEST case: An input given both ways is an error
% Each input given in the old positional form AND as a Name=Value option
figNum = 20006;
titleString = sprintf('TEST case: An input given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear polytopes;
polytopes(1).vertices = [0 0; 4 2; 2 4; -1 3; -2 1; 0 0];
polytopes(1).cost = 0.4;

callsGivenTwice = {
    @() fcn_VSkel_plotPolytopes(polytopes, figNum, '-', 2, FigNum=figNum)
    @() fcn_VSkel_plotPolytopes(polytopes, figNum, '-', 2, LineSpec='-')
    @() fcn_VSkel_plotPolytopes(polytopes, figNum, '-', 2, LineWidth=2)
    @() fcn_VSkel_plotPolytopes(polytopes, figNum, '-', 2, [0.5 0 0], Color=[0.5 0 0])
    @() fcn_VSkel_plotPolytopes(polytopes, figNum, '-', 2, [0 1 0 1], AxisLimits=[0 1 0 1])
    @() fcn_VSkel_plotPolytopes(polytopes, figNum, '-', 2, 'equal', AxisStyle='equal')
    @() fcn_VSkel_plotPolytopes(polytopes, figNum, '-', 2, [1 0 0 1 0.5], FillInfo=[1 0 0 1 0.5])
    @() fcn_VSkel_plotPolytopes(polytopes, 'FigNum', figNum, 'FigNum', figNum)
    };
for ith_call = 1:length(callsGivenTwice)
    flag_errored = false;
    try
        callsGivenTwice{ith_call}();
    catch
        flag_errored = true;
    end
    assert(flag_errored);
end

% Nothing was drawn
assert(isempty(findobj(figHandle,'Type','line')));

%% TEST case: Wrong numbers of inputs are errors
% (VertexSkeleton W014: the checks no case reached)
figNum = 20007;
titleString = sprintf('TEST case: Wrong numbers of inputs are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear polytopes;
polytopes(1).vertices = [0 0; 4 2; 2 4; -1 3; -2 1; 0 0];

% Each call, and the text its error message must contain
badCalls = {
    @() fcn_VSkel_plotPolytopes(polytopes, figNum),                                   'needs POLYTOPES';        % old form, LINE_SPEC and LINE_WIDTH missing
    @() fcn_VSkel_plotPolytopes(polytopes, figNum, '-', 2, [], [], [], [], [], 'AxisStyle', 'equal'), 'too many positional'};
for ith_call = 1:size(badCalls,1)
    flag_errored = false;
    try
        badCalls{ith_call,1}();
    catch ME
        flag_errored = true;
        assert(contains(ME.message, badCalls{ith_call,2}));
    end
    assert(flag_errored);
end

% Nothing was drawn
assert(isempty(findobj(figHandle,'Type','line')));

%% TEST case: The defaults, and an old-form input of the wrong size
% Name=Value calls without LineSpec or LineWidth draw solid lines of width
% 1. In the old form, a trailing input of a size that means nothing (2
% numbers) is ignored with a warning (VertexSkeleton W014)
figNum = 20008;
titleString = sprintf('TEST case: The defaults, and an old-form input of the wrong size');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear polytopes;
polytopes(1).vertices = [0 0; 4 2; 2 4; -1 3; -2 1; 0 0];

% The defaults
fcn_VSkel_plotPolytopes(polytopes, FigNum=figNum);
drawnLines = findobj(figHandle,'Type','line');
assert(isscalar(drawnLines));
assert(strcmp(drawnLines.LineStyle,'-') && drawnLines.LineWidth==1);

% The wrong size: warned, ignored, and the line still drawn. The warning is
% checked with lastwarn. Warnings are switched off for this call, then put
% back: a warning that is switched off is not printed but still sets
% lastwarn (checked in R2025b, 2026-12-16, VertexSkeleton W044), so the
% test runs quietly whatever state a test runner left the warnings in
oldWarningState = warning('off','all');
lastwarn('');
fcn_VSkel_plotPolytopes(polytopes, figNum, 'r-', 3, [1 2]);
warningText = lastwarn;
warning(oldWarningState);
assert(contains(warningText, 'Invalid argument'));
assert(numel(findobj(figHandle,'Type','line'))==2);

sgtitle(figHandle, titleString, 'Interpreter','none');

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

% The function only plots, so fast mode (FigNum=-1) skips the input checks
% and plots into the current figure; with no figure number it plots into a
% new figure.

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);
figure(figNum); close(figNum);

clear polytopes;
polytopes(1).vertices = [0 0; 4 2; 2 4; -1 3; -2 1; 0 0];

% With no figure number, the plot goes into a new figure
oldFigHandles = get(groot, 'Children');
fig = fcn_VSkel_plotPolytopes(polytopes, LineSpec='r-', LineWidth=2, FigNum=[]);
assert(~any(oldFigHandles==fig));
assert(~isempty(findobj(fig,'Type','line')));
close(fig);

%% Basic fast mode - FAST MODE plots into the current figure
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figHandle = figure(figNum); clf(figHandle);

clear polytopes;
polytopes(1).vertices = [0 0; 4 2; 2 4; -1 3; -2 1; 0 0];
polytopes(1).cost = 0.4;
polytopes(2).vertices = [5 0; 7 0; 7 2; 5 2; 5 0];
polytopes(2).cost = 0.8;

% Normal mode, into this figure, to compare with
figNormal = fcn_VSkel_plotPolytopes(polytopes, LineSpec='-', LineWidth=3, Color=[0.5 0 0], ...
    AxisLimits=[-3 8 -1 5], AxisStyle='equal', FillInfo=[1 0 0 1 0.5], FigNum=figNum);
plottedNormal = fcn_INTERNAL_plottedData(figNormal);

% Fast mode, into the current figure (made current by its handle, which
% does not bring it forward). No figure(-1) is called.
clf(figHandle);
set(groot,'CurrentFigure',figHandle);
figFast = fcn_VSkel_plotPolytopes(polytopes, LineSpec='-', LineWidth=3, Color=[0.5 0 0], ...
    AxisLimits=[-3 8 -1 5], AxisStyle='equal', FillInfo=[1 0 0 1 0.5], FigNum=-1);
plottedFast = fcn_INTERNAL_plottedData(figFast);

% The same figure, with the same plot
assert(isequal(figFast, figHandle));
assert(isequaln(plottedFast, plottedNormal));
assert(numel(plottedFast)==4); % two fills, the outline, and the axes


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

%% BUG case 90001: fast mode called figure(-1) and stopped (VertexSkeleton W013)
% Before 2026_12_13, FigNum=-1 (and the old positional -1) reached
% figure(-1), which is an error. Now fast mode plots into the current
% figure.
figNum = 90001;
titleString = sprintf('BUG case 90001: fast mode called figure(-1) and stopped (VertexSkeleton W013)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear polytopes;
polytopes(1).vertices = [0 0; 1 0; 1 1; 0 1; 0 0];

% Both forms of fast mode run, and draw the square into the current figure
set(groot,'CurrentFigure',figHandle);
figOld = fcn_VSkel_plotPolytopes(polytopes, -1, 'b-', 2);
assert(isequal(figOld, figHandle));
assert(~isempty(findall(figHandle,'Type','line')));

clf(figHandle);
set(groot,'CurrentFigure',figHandle);
figNew = fcn_VSkel_plotPolytopes(polytopes, LineSpec='b-', LineWidth=2, FigNum=-1);
assert(isequal(figNew, figHandle));
assert(~isempty(findall(figHandle,'Type','line')));

sgtitle(figHandle, titleString, 'Interpreter','none');

%% BUG case 90002: an axes handle gave back no figure handle (VertexSkeleton W013)
% Given an axes handle in place of a figure number, the function plotted
% into those axes but its output, fig, was never set, so asking for it was
% an error. Now it gives back the figure that holds the axes, and plots
% only into the axes given.
figNum = 90002;
titleString = sprintf('BUG case 90002: an axes handle gave back no figure handle (VertexSkeleton W013)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Two side-by-side axes; plot into the first one only
axesLeft  = subplot(1,2,1,'Parent',figHandle);
axesRight = subplot(1,2,2,'Parent',figHandle);

clear polytopes;
polytopes(1).vertices = [0 0; 1 0; 1 1; 0 1; 0 0];

% Old positional form, then the Name=Value form
figOld = fcn_VSkel_plotPolytopes(polytopes, axesLeft, 'b-', 2);
figNew = fcn_VSkel_plotPolytopes(polytopes, LineSpec='r--', LineWidth=1, FigNum=axesLeft);

% Both give back the figure that holds the axes
assert(isequal(figOld, figHandle));
assert(isequal(figNew, figHandle));

% Both outlines are in the left axes; nothing is in the right axes
assert(numel(findobj(axesLeft,'Type','line'))==2);
assert(isempty(findobj(axesRight,'Type','line')));

sgtitle(figHandle, titleString, 'Interpreter','none');

%% Fail conditions
if 1==0

    % (none yet)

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

%% fcn_INTERNAL_plottedData
function plotted = fcn_INTERNAL_plottedData(figHandle)
% Lists what is drawn in a figure, in the order it was drawn: the points,
% style, color and width of every line, each fill's corners, color and
% opacity, and the axes' limits and aspect ratio. Two figures with equal
% lists show the same plot.
plotted = {};
drawnObjects = flipud(findall(figHandle,'Type','line','-or','Type','patch'));
for ith_object = 1:numel(drawnObjects)
    thisObject = drawnObjects(ith_object);
    switch thisObject.Type
        case 'line'
            plotted{end+1} = {'line', thisObject.XData, thisObject.YData, thisObject.LineStyle, thisObject.Color, thisObject.LineWidth}; %#ok<AGROW>
        case 'patch'
            plotted{end+1} = {'patch', thisObject.Vertices, thisObject.FaceColor, thisObject.FaceAlpha}; %#ok<AGROW>
    end
end
axesHandle = findobj(figHandle,'Type','axes');
if isscalar(axesHandle)
    plotted{end+1} = {'axes', axesHandle.XLim, axesHandle.YLim, axesHandle.DataAspectRatioMode, axesHandle.PlotBoxAspectRatioMode};
end
end % Ends fcn_INTERNAL_plottedData
