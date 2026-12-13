% script_test_fcn_VSkel_plotVertexSkeleton_2DConvex.m
% tests fcn_VSkel_plotVertexSkeleton_2DConvex.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2025_04_29 by Sean Brennan
% - first written by S. Brennan by pulling function out of
%   % MapGen_polytopeFindVertexSkeleton
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - moved to test script template v1.2 (VertexSkeleton W003, D019): DEMO,
%   % TEST, FAST, BUG and fail sections; 5-digit figure numbers; plots
%   % checked in the case's own figure, not gcf
%   % * The one "Basic Examples" case (old figure 1001) is DEMO 10001. The
%   %   % "Advanced examples" section was empty and is now the empty TEST
%   %   % section. The function only plots, so there are no FAST cases.
%   % * No BUG cases or fail conditions yet; nothing dropped
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the function takes FigNum=... (VertexSkeleton W006, D020): the DEMO
%   % call uses it; added TEST case 20001 (the old positional and new
%   % Name=Value calls draw the same plot, and both stop without a figure
%   % number) and TEST case 20002 (giving the figure number both ways is
%   % an error)
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - fast mode (FigNum=-1) now plots into the current figure
%   % (VertexSkeleton W013): TEST case 20001 no longer expects -1 to be an
%   % error; new FAST cases 80001 (no figure number is an error) and 80002
%   % (fast mode draws the same plot as normal mode), and BUG case 90001
%   % (both forms of fast mode run and draw)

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
% h_fig = fcn_VSkel_plotVertexSkeleton_2DConvex(vertices, projection_vectors, cut_distance, FigNum=figNum)

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: BASIC example
figNum = 10001;
titleString = sprintf('DEMO case: BASIC example');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The skeleton of a four-sided convex shape: its vertices and the
% direction each vertex moves for a cut of 1, at each of three cut
% distances
clear verticies projection_vectors cut_distance
verticies{1} = [
     0     0
    10     0
     5    10
     0     5
     0     0];
verticies{2} = [
    4.2794    3.5355
    4.0314    4.0314
    3.5355    3.5355
    4.2794    3.5355];
verticies{3} = [
    3.9809    3.7200
    3.9809    3.7200];
projection_vectors{1} = [
    1.0000    1.0000
    -1.6180    1.0000
    -0.2740   -1.6882
    1.0000   -0.4142
    1.0000    1.0000];
projection_vectors{2} = [
    -1.6180    1.0000
    -0.2740   -1.6882
    2.4142    1.0000
    -1.6180    1.0000];
projection_vectors{3} = [
    0     0
    0     0];

cut_distance = [
    0
    3.5355
    3.7200];

% The call, exactly as you would type it:
%   verticies          - the vertices at the start of each stage, a cell array
%   projection_vectors - how each vertex moves for a cut of 1, per stage
%   cut_distance       - the cut distance at the start of each stage
%   FigNum=figNum      - the figure to plot into
fcn_VSkel_plotVertexSkeleton_2DConvex(verticies, projection_vectors, cut_distance, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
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

%% TEST case: Old positional and new Name=Value calls give the same results
% Both calls draw into the same figure (cleared in between), so the figure
% handles they give back, and everything drawn, must be equal. Without a
% figure number the function has no figure to plot into, so every form
% stops with an error. (Fast mode, -1, plots into the current figure: FAST
% case 80002.)
figNum = 20001;
titleString = sprintf('TEST case: Old positional and new Name=Value calls give the same results');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The skeleton of DEMO case 10001
[verticies, projection_vectors, cut_distance] = fcn_INTERNAL_demoSkeleton();

% With the figure number given
h_figOld = fcn_VSkel_plotVertexSkeleton_2DConvex(verticies, projection_vectors, cut_distance, figNum);
plottedOld = fcn_INTERNAL_plottedData(h_figOld);
clf(figHandle);
h_figNew = fcn_VSkel_plotVertexSkeleton_2DConvex(verticies, projection_vectors, cut_distance, FigNum=figNum);
plottedNew = fcn_INTERNAL_plottedData(h_figNew);
assert(isequal(h_figOld, h_figNew));
assert(isequal(plottedOld, plottedNew));
assert(~isempty(plottedNew));

% Without a figure number: every form stops with an error
callsWithoutFigure = {
    @() fcn_VSkel_plotVertexSkeleton_2DConvex(verticies, projection_vectors, cut_distance)
    @() fcn_VSkel_plotVertexSkeleton_2DConvex(verticies, projection_vectors, cut_distance, [])
    @() fcn_VSkel_plotVertexSkeleton_2DConvex(verticies, projection_vectors, cut_distance, FigNum=[])
    };
for ith_call = 1:length(callsWithoutFigure)
    flag_errored = false;
    try
        callsWithoutFigure{ith_call}();
    catch
        flag_errored = true;
    end
    assert(flag_errored);
end

sgtitle(figHandle, titleString, 'Interpreter','none');

%% TEST case: An input given both ways is an error
% The figure number given as the positional fig_num AND as FigNum=...
figNum = 20002;
titleString = sprintf('TEST case: An input given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The skeleton of DEMO case 10001
[verticies, projection_vectors, cut_distance] = fcn_INTERNAL_demoSkeleton();

flag_errored = false;
try
    fcn_VSkel_plotVertexSkeleton_2DConvex(verticies, projection_vectors, cut_distance, figNum, FigNum=figNum);
catch
    flag_errored = true;
end
assert(flag_errored);

% Nothing was drawn
assert(isempty(findobj(figHandle,'Type','quiver')));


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
% and plots into the current figure; with no figure number it stops with
% an error.

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);
figure(figNum); close(figNum);

[verticies, projection_vectors, cut_distance] = fcn_INTERNAL_demoSkeleton();

% With no figure number there is nothing to plot into: an error, and no
% figure is opened
oldFigHandles = get(groot, 'Children');
flag_errored = false;
try
    fcn_VSkel_plotVertexSkeleton_2DConvex(verticies, projection_vectors, cut_distance, FigNum=[]);
catch ME
    flag_errored = contains(ME.message,'needs a figure number');
end
assert(flag_errored);
assert(isequal(get(groot, 'Children'), oldFigHandles));

%% Basic fast mode - FAST MODE plots into the current figure
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figHandle = figure(figNum); clf(figHandle);

[verticies, projection_vectors, cut_distance] = fcn_INTERNAL_demoSkeleton();

% Normal mode, into this figure, to compare with
h_figNormal = fcn_VSkel_plotVertexSkeleton_2DConvex(verticies, projection_vectors, cut_distance, FigNum=figNum);
plottedNormal = fcn_INTERNAL_plottedData(h_figNormal);

% Fast mode, into the current figure (made current by its handle, which
% does not bring it forward)
clf(figHandle);
set(groot,'CurrentFigure',figHandle);
h_figFast = fcn_VSkel_plotVertexSkeleton_2DConvex(verticies, projection_vectors, cut_distance, FigNum=-1);
plottedFast = fcn_INTERNAL_plottedData(h_figFast);

% The same figure, with the same plot
assert(isequal(h_figFast, figHandle));
assert(isequal(plottedFast, plottedNormal));
assert(~isempty(plottedFast));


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

%% BUG case 90001: fast mode stopped with an error (VertexSkeleton W013)
% Before 2026_12_13, FigNum=-1 (and the old positional -1) stopped with
% "needs a figure number". Now fast mode plots into the current figure.
figNum = 90001;
titleString = sprintf('BUG case 90001: fast mode stopped with an error (VertexSkeleton W013)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

[verticies, projection_vectors, cut_distance] = fcn_INTERNAL_demoSkeleton();

% Both forms of fast mode run, and draw arrows into the current figure
set(groot,'CurrentFigure',figHandle);
h_figOld = fcn_VSkel_plotVertexSkeleton_2DConvex(verticies, projection_vectors, cut_distance, -1);
assert(isequal(h_figOld, figHandle));
assert(~isempty(findall(figHandle,'Type','quiver')));

clf(figHandle);
set(groot,'CurrentFigure',figHandle);
h_figNew = fcn_VSkel_plotVertexSkeleton_2DConvex(verticies, projection_vectors, cut_distance, FigNum=-1);
assert(isequal(h_figNew, figHandle));
assert(~isempty(findall(figHandle,'Type','quiver')));

sgtitle(figHandle, titleString, 'Interpreter','none');

%% Fail conditions
if 1==0

    %% Fails because there is no figure number: the function only plots
    [verticies, projection_vectors, cut_distance] = fcn_INTERNAL_demoSkeleton();
    fcn_VSkel_plotVertexSkeleton_2DConvex(verticies, projection_vectors, cut_distance);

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
% Lists what is drawn in a figure, in the order it was drawn: the points of
% every line, the start and length of every arrow, and every text label
% with its place. Two figures with equal lists show the same plot.
plotted = {};
drawnObjects = flipud(findall(figHandle,'Type','line','-or','Type','quiver','-or','Type','text'));
for ith_object = 1:numel(drawnObjects)
    thisObject = drawnObjects(ith_object);
    switch thisObject.Type
        case 'line'
            plotted{end+1} = {'line', thisObject.XData, thisObject.YData}; %#ok<AGROW>
        case 'quiver'
            plotted{end+1} = {'quiver', thisObject.XData, thisObject.YData, thisObject.UData, thisObject.VData}; %#ok<AGROW>
        case 'text'
            plotted{end+1} = {'text', thisObject.String, thisObject.Position}; %#ok<AGROW>
    end
end
end % Ends fcn_INTERNAL_plottedData

%% fcn_INTERNAL_demoSkeleton
function [verticies, projection_vectors, cut_distance] = fcn_INTERNAL_demoSkeleton()
% The skeleton of DEMO case 10001 (a four-sided convex shape at three cut
% distances), for the TEST cases, which cannot see the DEMO's variables
verticies{1} = [0 0; 10 0; 5 10; 0 5; 0 0];
verticies{2} = [4.2794 3.5355; 4.0314 4.0314; 3.5355 3.5355; 4.2794 3.5355];
verticies{3} = [3.9809 3.7200; 3.9809 3.7200];
projection_vectors{1} = [1 1; -1.6180 1; -0.2740 -1.6882; 1 -0.4142; 1 1];
projection_vectors{2} = [-1.6180 1; -0.2740 -1.6882; 2.4142 1; -1.6180 1];
projection_vectors{3} = [0 0; 0 0];
cut_distance = [0; 3.5355; 3.7200];
end % Ends fcn_INTERNAL_demoSkeleton
