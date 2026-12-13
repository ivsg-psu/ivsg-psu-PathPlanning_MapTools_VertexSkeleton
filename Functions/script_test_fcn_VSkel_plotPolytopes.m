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

% TO-DO:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu
% - The function still takes the old positional fig_num; the calls change
%   % to FigNum=... when the function moves to Name=Value options (W006)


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

%% DEMO case: BASIC example
figNum = 10001;
titleString = sprintf('DEMO case: BASIC example');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% One polytope: its corners in order, first corner repeated at the end
clear polytopes;
polytopes(1).vertices = [0 0; 4 2; 2 4; -1 3; -2 1; 0 0];

% The call, exactly as you would type it:
%   polytopes  - the polytopes to plot, defined above
%   figNum     - the figure to plot into
%   line_spec  - the line style, here a solid line
%   line_width - the line width
line_spec = '-';
line_width = 3;
fcn_VSkel_plotPolytopes(polytopes, figNum, line_spec, line_width);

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

% [FIG]=fcn_VSkel_plotPolytopes(POLYTOPES,FIG_NUM,LINE_SPEC,LINE_WIDTH,COLOR)
% allows the user to specify the input:
% COLOR: a 1-by-3 vector to specify the RGB plot colors [Red Green Blue],
% where 0 <= Red,Green,Blue <= 1

% The call, exactly as you would type it:
%   polytopes   - the polytopes to plot, defined above
%   figNum      - the figure to plot into
%   line_spec   - the line style, here a solid line
%   line_width  - the line width
%   line_color1 - the line color, [Red Green Blue], here dark red
line_spec = '-';
line_width = 3;
line_color1 = [0.5 0 0];
fcn_VSkel_plotPolytopes(polytopes, figNum, line_spec, line_width, line_color1);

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
%   polytopes  - the polytopes to plot, defined above
%   figNum     - the figure to plot into
%   line_spec  - the line style, here a solid line
%   line_width - the line width, here a wide line
line_spec = '-';
line_width = 7;
fcn_VSkel_plotPolytopes(polytopes, figNum, line_spec, line_width);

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

% The call, exactly as you would type it:
%   polytopes  - the polytopes to plot, defined above
%   []         - a blank figure number: opens a new figure
%   line_spec  - the line style, here a solid line
%   line_width - the line width
% The output, fig1, is the new figure.
line_spec = '-';
line_width = 3;
fig1 = fcn_VSkel_plotPolytopes(polytopes, [], line_spec, line_width);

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
%   polytopes   - the polytopes to plot, defined above
%   figNum      - the figure to plot into
%   line_spec   - the line style, here a solid line
%   line_width  - the line width
%   axis_limits - the axes' limits, [xstart xend ystart yend]
line_spec = '-';
line_width = 3;
axis_limits = [0 1 0 1];
fig1 = fcn_VSkel_plotPolytopes(polytopes, figNum, line_spec, line_width, axis_limits);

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
%   polytopes   - the polytopes to plot, defined above
%   figNum      - the figure to plot into
%   line_spec   - the line style, here a solid line
%   line_width  - the line width
%   axis_limits - the axes' limits, [xstart xend ystart yend]
%   axis_style  - the axes' style, such as 'square' or 'equal'
line_spec = '-';
line_width = 3;
line_color1 = [0 1 0]; %#ok<NASGU> % Green (not passed in this case)
axis_limits = [-1 10 -1 10];
axis_style = 'square';
fig1 = fcn_VSkel_plotPolytopes(polytopes, figNum, line_spec, line_width, axis_limits, axis_style);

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
%   polytopes   - the polytopes to plot, defined above
%   figNum      - the figure to plot into
%   line_spec   - the line style, here a solid line
%   line_width  - the line width
%   axis_limits - the axes' limits, [xstart xend ystart yend]
%   axis_style  - the axes' style, such as 'square' or 'equal'
%   fill_info   - [fill on (1) or off (0), Red, Green, Blue, opacity]
line_spec = '-';
line_width = 3;
line_color1 = [0 1 0]; %#ok<NASGU> % Green (not passed in this case)
axis_limits = [-10 10 -10 10];
axis_style = 'square';
fill_info = [1 0 0 1 0.5];
fig1 = fcn_VSkel_plotPolytopes(polytopes, figNum, line_spec, line_width, axis_limits, axis_style, fill_info);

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

% None - cannot do fast mode on plotting routines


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
