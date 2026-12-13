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
    [Centroid, Area] = fcn_VSkel_polytopeCentroidAndArea([x, y], []);
end
slow_method = toc;

% Fast mode, figNum=-1
tic;
for ith_test = 1:Niterations
    [Centroid, Area] = fcn_VSkel_polytopeCentroidAndArea([x, y], -1);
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

%% BUG
% (none yet)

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
