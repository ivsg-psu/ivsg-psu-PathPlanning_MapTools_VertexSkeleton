% script_test_fcn_VSkel_polytopeCentroidAndArea.m
% tests fcn_VSkel_polytopeCentroidAndArea.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2021_07_02 by Sean Brennan
% - first write of script
%
% 2025_04_29 by Sean Brennan
% - copied test script out of MapGen and into VSkel
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - moved to test script template v1.2 (VertexSkeleton W003, Q020 A, the
%   % sample script for the other 16): DEMO, TEST, FAST, BUG and fail
%   % sections; 5-digit figure numbers; plots checked in the case's own
%   % figure, not gcf
%   % * The three old cases are kept: the figure case is DEMO 10001, the
%   %   % two cases without a figure are FAST 80001 and 80002. Their
%   %   % leftover "if 1==1" plots are dropped: they drew into a new figure
%   %   % right after checking that none had opened.
%   % * New: TEST cases 20001 and 20002 (a square, both directions), a
%   %   % speed comparison (80003), and fail conditions
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the function now takes FigNum=... (VertexSkeleton W006, D020): the
%   % DEMO call and FAST cases 80001 and 80002 use the new form; new TEST
%   % cases 20003 (old and new forms give the same results) and 20004 (the
%   % figure number given both ways is an error)
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - added BUG cases 90001 (a clockwise triangle, with and without a
%   % figure, and a clockwise four-sided shape whose centroid is not the
%   % mean of its corners) and 90002 (a shape with no area, with a
%   % figure) for VertexSkeleton B020; the speed loops of FAST case 80003
%   % keep no outputs (~), as only their time is used
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST case 20005: bad corners are refused by the arguments block's
%   % check (fcn_VSkel_checkInput), also in fast mode (VertexSkeleton
%   % W041, D053)

% TO-DO:
%
% (none)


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

%% DEMO case: Centroid and area of a ten-sided shape
figNum = 10001;
titleString = sprintf('DEMO case: Centroid and area of a ten-sided shape');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The shape: its corners in order, one row per corner, columns x and y,
% with the first corner repeated at the end to close it
x = [3; 4; 2; -1; -2; -3; -4; -2; 1; 2; 3];
y = [1; 2; 2; 3; 2; -1; -2; -3; -3; -2; 1];
vertices = [x, y];

% The call, exactly as you would type it:
%   vertices - the corners of the shape, defined above
%   FigNum   - the figure to plot into (omit it for no plot)
[Centroid, Area] = fcn_VSkel_polytopeCentroidAndArea(vertices, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(isnumeric(Centroid));
assert(isnumeric(Area));

% Check variable sizes
assert(isequal(size(Centroid),[1 2]));
assert(isscalar(Area));

% Check variable values
assert(isequal(round(Centroid,4),[-0.1462,-0.2222]));
assert(isequal(round(Area,4),28.5));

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

%% TEST case: A 2 by 2 square
figNum = 20001;
titleString = sprintf('TEST case: A 2 by 2 square');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Worked by hand: area 4, centroid at the middle, (1,1)
[Centroid, Area] = fcn_VSkel_polytopeCentroidAndArea([0 0; 2 0; 2 2; 0 2; 0 0], []);

assert(max(abs(Centroid - [1 1]))<1E-12);
assert(abs(Area - 4)<1E-12);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The same square, clockwise
figNum = 20002;
titleString = sprintf('TEST case: The same square, clockwise');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The area is unsigned (the function's header), so the direction of the
% corners does not change the results
[Centroid, Area] = fcn_VSkel_polytopeCentroidAndArea(flipud([0 0; 2 0; 2 2; 0 2; 0 0]), []);

assert(max(abs(Centroid - [1 1]))<1E-12);
assert(abs(Area - 4)<1E-12);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Old positional and new Name=Value calls give the same results
figNum = 20003;
titleString = sprintf('TEST case: Old positional and new Name=Value calls give the same results');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

x = [3; 4; 2; -1; -2; -3; -4; -2; 1; 2; 3];
y = [1; 2; 2; 3; 2; -1; -2; -3; -3; -2; 1];
vertices = [x, y];

% No figure number at all, empty, and fast mode, each both ways
[CentroidNone, AreaNone] = fcn_VSkel_polytopeCentroidAndArea(vertices);
[CentroidOld,  AreaOld]  = fcn_VSkel_polytopeCentroidAndArea(vertices, []);
[CentroidNew,  AreaNew]  = fcn_VSkel_polytopeCentroidAndArea(vertices, FigNum=[]);
assert(isequal(CentroidOld,CentroidNew,CentroidNone));
assert(isequal(AreaOld,AreaNew,AreaNone));

[CentroidOld, AreaOld] = fcn_VSkel_polytopeCentroidAndArea(vertices, -1);
[CentroidNew, AreaNew] = fcn_VSkel_polytopeCentroidAndArea(vertices, FigNum=-1);
assert(isequal(CentroidOld,CentroidNew,CentroidNone));
assert(isequal(AreaOld,AreaNew,AreaNone));

% With a figure: both forms plot into the figure given
[CentroidOld, AreaOld] = fcn_VSkel_polytopeCentroidAndArea(vertices, figNum);
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(findobj(figHandle,'Type','axes')));
close(figHandle);
[CentroidNew, AreaNew] = fcn_VSkel_polytopeCentroidAndArea(vertices, FigNum=figNum);
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(findobj(figHandle,'Type','axes')));
close(figHandle);
assert(isequal(CentroidOld,CentroidNew,CentroidNone));
assert(isequal(AreaOld,AreaNew,AreaNone));

%% TEST case: An input given both ways is an error
figNum = 20004;
titleString = sprintf('TEST case: An input given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The figure number given as the old positional input AND as FigNum. The
% error must be the function's own "given twice" error, not some other one.
flag_errored = false;
try
    fcn_VSkel_polytopeCentroidAndArea([0 0; 2 0; 2 2; 0 2; 0 0], figNum, FigNum=figNum);
catch ME
    flag_errored = contains(ME.message,'given twice');
end
assert(flag_errored);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Bad corners are refused, also in fast mode
figNum = 20005;
titleString = sprintf('TEST case: Bad corners are refused, also in fast mode');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The check sits in the arguments block (fcn_VSkel_checkInput), so it runs
% whatever the figure number, -1 included. Each bad input must stop with
% the identifier VSkel:badInput.
badCorners = {[0 0 0; 1 0 0; 0 1 0], [0 1 1 0], ['ab';'cd'], [0 0; NaN NaN; 1 1], zeros(0,2)};
for ith_case = 1:numel(badCorners)
    for thisFigNum = {[], -1}
        flag_refused = false;
        try
            fcn_VSkel_polytopeCentroidAndArea(badCorners{ith_case}, FigNum=thisFigNum{1});
        catch ME
            flag_refused = strcmp(ME.identifier,'VSkel:badInput');
        end
        assert(flag_refused, 'Bad corners %d were not refused', ith_case);
    end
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

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);
figure(figNum); close(figNum);

x = [3; 4; 2; -1; -2; -3; -4; -2; 1; 2; 3];
y = [1; 2; 2; 3; 2; -1; -2; -3; -3; -2; 1];
[Centroid, Area] = fcn_VSkel_polytopeCentroidAndArea([x, y], FigNum=[]);

assert(isequal(round(Centroid,4),[-0.1462,-0.2222]));
assert(isequal(round(Area,4),28.5));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

x = [3; 4; 2; -1; -2; -3; -4; -2; 1; 2; 3];
y = [1; 2; 2; 3; 2; -1; -2; -3; -3; -2; 1];
[Centroid, Area] = fcn_VSkel_polytopeCentroidAndArea([x, y], FigNum=-1);

assert(isequal(round(Centroid,4),[-0.1462,-0.2222]));
assert(isequal(round(Area,4),28.5));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 100;
x = [3; 4; 2; -1; -2; -3; -4; -2; 1; 2; 3];
y = [1; 2; 2; 3; 2; -1; -2; -3; -3; -2; 1];

% Normal mode
tic;
for ith_test = 1:Niterations
    [~, ~] = fcn_VSkel_polytopeCentroidAndArea([x, y], []); % both outputs asked for, only the time is kept
end
slow_method = toc;

% Fast mode, figNum=-1
tic;
for ith_test = 1:Niterations
    [~, ~] = fcn_VSkel_polytopeCentroidAndArea([x, y], -1); % both outputs asked for, only the time is kept
end
fast_method = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% Plot results as bar chart
figure(373737);
clf;
hold on;
barLabels = {'Normal mode','Fast mode (figNum=-1)'};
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

%% BUG case 90001: a clockwise shape that is not symmetric (VertexSkeleton B020)
% The centroid was the mean of the corners whenever the corners went
% clockwise, which is right only for symmetric shapes, and with a figure
% number the function stopped on unset Cx, Cy. Worked by hand:
%  * A right triangle with legs 4 (along x) and 2 (along y) has area
%    4*2/2 = 4 and centroid ((0+4+0)/3, (0+0+2)/3) = (4/3, 2/3). For a
%    triangle the mean of the corners IS the centroid, so this shape
%    guards only the figure error, not the wrong centroid.
%  * The four-sided shape (0,0), (4,0), (4,2), (0,6) guards the centroid:
%    it is a 4 by 2 rectangle (area 8, centroid (2,1)) plus the triangle
%    (0,2), (4,2), (0,6) (area 4*4/2 = 8, centroid (4/3, 10/3)), so its
%    area is 16 and its centroid ((2+4/3)/2, (1+10/3)/2) = (5/3, 13/6).
%    The mean of its corners, the old answer, is (2, 2): wrong.
figNum = 90001;
titleString = sprintf('BUG case 90001: a clockwise shape that is not symmetric (VertexSkeleton B020)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

clockwiseTriangle = flipud([0 0; 4 0; 0 2; 0 0]);

% Without a figure
[Centroid, Area] = fcn_VSkel_polytopeCentroidAndArea(clockwiseTriangle);
assert(max(abs(Centroid - [4/3 2/3]))<1E-12);
assert(abs(Area - 4)<1E-12);

% The same triangle counter-clockwise gives the same results
[CentroidCCW, AreaCCW] = fcn_VSkel_polytopeCentroidAndArea(flipud(clockwiseTriangle));
assert(max(abs(CentroidCCW - Centroid))<1E-12);
assert(abs(AreaCCW - Area)<1E-12);

% The four-sided shape, clockwise: the centroid, not the mean of corners
clockwiseQuad = flipud([0 0; 4 0; 4 2; 0 6; 0 0]);
[Centroid, Area] = fcn_VSkel_polytopeCentroidAndArea(clockwiseQuad);
assert(max(abs(Centroid - [5/3 13/6]))<1E-12);
assert(abs(Area - 16)<1E-12);

% ... and the same results counter-clockwise
[CentroidCCW, AreaCCW] = fcn_VSkel_polytopeCentroidAndArea(flipud(clockwiseQuad));
assert(max(abs(CentroidCCW - Centroid))<1E-12);
assert(abs(AreaCCW - Area)<1E-12);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% With a figure: no error, the same results, and the centroid is drawn
[Centroid, Area] = fcn_VSkel_polytopeCentroidAndArea(clockwiseTriangle, FigNum=figNum);
assert(max(abs(Centroid - [4/3 2/3]))<1E-12);
assert(abs(Area - 4)<1E-12);

figHandle = findall(groot,'Type','figure','Number',figNum);
sgtitle(figHandle, titleString, 'Interpreter','none');
lineHandles = findall(figHandle,'Type','line');
flag_centroidDrawn = false;
for ith_line = 1:numel(lineHandles)
    if isscalar(lineHandles(ith_line).XData) && ...
            abs(lineHandles(ith_line).XData - 4/3)<1E-12 && abs(lineHandles(ith_line).YData - 2/3)<1E-12
        flag_centroidDrawn = true;
    end
end
assert(flag_centroidDrawn);

%% BUG case 90002: a shape with no area, with a figure (VertexSkeleton B020)
% A line traced out and back has no area, so the centroid is the mean of
% its corners. With a figure number the plot used Cx, Cy, which are not set
% for such a shape, and stopped with an error.
figNum = 90002;
titleString = sprintf('BUG case 90002: a shape with no area, with a figure (VertexSkeleton B020)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The corners (0,0) and (2,0), then back to the start: their mean is (1,0)
[Centroid, Area] = fcn_VSkel_polytopeCentroidAndArea([0 0; 2 0; 0 0], FigNum=figNum);
assert(max(abs(Centroid - [1 0]))<1E-12);
assert(Area==0);

figHandle = findall(groot,'Type','figure','Number',figNum);
sgtitle(figHandle, titleString, 'Interpreter','none');
assert(~isempty(findobj(figHandle,'Type','axes')));

%% Fail conditions
if 1==0

    %% Fails because vertices has three columns
    fcn_VSkel_polytopeCentroidAndArea([0 0 0; 1 0 0; 1 1 0; 0 0 0]);

    %% Fails because vertices is a row of x values, not columns of x and y
    fcn_VSkel_polytopeCentroidAndArea([0 1 1 0]);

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
