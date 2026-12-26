% script_test_fcn_VSkel_polytopeFindVertexAngles.m
% tests fcn_VSkel_polytopeFindVertexAngles.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2021_08_01
% - first written by S. Brennan
%
% 2025_04_29 by Sean Brennan
% - copied test script out of MapGen and into VSkel
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - moved to test script template v1.2 (VertexSkeleton W003, D019): DEMO,
%   % TEST, FAST, BUG and fail sections; 5-digit figure numbers; plots
%   % checked in the case's own figure, not gcf
%   % * The five old cases (numbered 9001 to 9005, but not bug cases) are
%   %   % kept: the square with a figure (9001) is DEMO 10001, the triangle
%   %   % (9004) and the random polytope (9005) are TEST 20001 and 20002,
%   %   % and the two square cases without a figure (9002, 9003) are FAST
%   %   % 80001 and 80002
%   % * The old header's last separator line is dropped
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the function now takes FigNum=... (VertexSkeleton W006, D020): the
%   % DEMO call and FAST cases 80001 and 80002 use the new form; new TEST
%   % cases 20003 (old and new forms give the same results) and 20004 (the
%   % figure number given both ways is an error)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new BUG case 90001: right angles of a turned box give real angles
%   % (VertexSkeleton B038, found by MapGenClassLibrary)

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

%% DEMO case: Vertex angles of a square
figNum = 10001;
titleString = sprintf('DEMO case: Vertex angles of a square');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The polytope: its corners in order, one row per corner, columns x and y,
% with the first corner repeated at the end to close it
vertices = [0 0; 1 0; 1 1; 0 1; 0 0];

% The call, exactly as you would type it:
%   vertices - the corners of the polytope, defined above
%   FigNum   - the figure to plot into (omit it for no plot)
angles = fcn_VSkel_polytopeFindVertexAngles(vertices, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% The angles turned at the corners of a closed shape add up to 360 degrees
assert(1000*eps>abs(360-sum(angles)*180/pi));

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

%% TEST case: A triangle
figNum = 20001;
titleString = sprintf('TEST case: A triangle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 1 1; 0 1; 0 0];
angles =...
    fcn_VSkel_polytopeFindVertexAngles(...
    vertices,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

assert(1000*eps>abs(360-sum(angles)*180/pi));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Random polytope
figNum = 20002;
titleString = sprintf('TEST case: Random polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 2 2; 0 1; 0 0];

% Basic example of vertex calculation
angles =...
    fcn_VSkel_polytopeFindVertexAngles(...
    vertices,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

assert(1000*eps>abs(360-sum(angles)*180/pi));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Old positional and new Name=Value calls give the same results
figNum = 20003;
titleString = sprintf('TEST case: Old positional and new Name=Value calls give the same results');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vertices = [0 0; 2 2; 0 1; 0 0];

% No figure number at all, empty, and fast mode, each both ways
[anglesNone, inNone, outNone] = fcn_VSkel_polytopeFindVertexAngles(vertices);
[anglesOld, inOld, outOld] = fcn_VSkel_polytopeFindVertexAngles(vertices, []);
[anglesNew, inNew, outNew] = fcn_VSkel_polytopeFindVertexAngles(vertices, FigNum=[]);
assert(isequal(anglesOld,anglesNew,anglesNone));
assert(isequal(inOld,inNew,inNone));
assert(isequal(outOld,outNew,outNone));

[anglesOld, inOld, outOld] = fcn_VSkel_polytopeFindVertexAngles(vertices, -1);
[anglesNew, inNew, outNew] = fcn_VSkel_polytopeFindVertexAngles(vertices, FigNum=-1);
assert(isequal(anglesOld,anglesNew,anglesNone));
assert(isequal(inOld,inNew,inNone));
assert(isequal(outOld,outNew,outNone));

% With a figure: both forms plot into the figure given
[anglesOld, inOld, outOld] = fcn_VSkel_polytopeFindVertexAngles(vertices, figNum);
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(findobj(figHandle,'Type','axes')));
close(figHandle);
[anglesNew, inNew, outNew] = fcn_VSkel_polytopeFindVertexAngles(vertices, FigNum=figNum);
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(findobj(figHandle,'Type','axes')));
close(figHandle);
assert(isequal(anglesOld,anglesNew,anglesNone));
assert(isequal(inOld,inNew,inNone));
assert(isequal(outOld,outNew,outNone));

%% TEST case: An input given both ways is an error
figNum = 20004;
titleString = sprintf('TEST case: An input given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The figure number given as the old positional input AND as FigNum. The
% error must be the function's own "given twice" error, not some other one.
flag_errored = false;
try
    fcn_VSkel_polytopeFindVertexAngles([0 0; 1 0; 1 1; 0 1; 0 0], figNum, FigNum=figNum);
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

vertices = [0 0; 1 0; 1 1; 0 1; 0 0];
angles =...
    fcn_VSkel_polytopeFindVertexAngles(...
    vertices,FigNum=[]);

assert(1000*eps>abs(360-sum(angles)*180/pi));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

vertices = [0 0; 1 0; 1 1; 0 1; 0 0];
angles =...
    fcn_VSkel_polytopeFindVertexAngles(...
    vertices,FigNum=-1);

assert(1000*eps>abs(360-sum(angles)*180/pi));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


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

%% BUG case 90001: right angles of a turned box give real angles (VertexSkeleton B038)
% The angles came from asin and acos. Rounding can make a product of two unit
% vectors just larger than 1, and the angle then came out complex: at 37 of
% these 101 turns of a 2 x 1 box. Every outside angle of a box is pi/2.
figNum = 90001;
titleString = sprintf('BUG case: right angles of a turned box give real angles (VertexSkeleton B038)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

box = [0 0; 2 0; 2 1; 0 1; 0 0];
for turnAngle = linspace(0,2*pi,101)
    turnedBox = box*[cos(turnAngle) sin(turnAngle); -sin(turnAngle) cos(turnAngle)];
    angles = fcn_VSkel_polytopeFindVertexAngles(turnedBox, FigNum=-1);
    assert(isreal(angles));
    assert(max(abs(angles - pi/2))<1E-10);
end

% The ends of a line segment turn straight back: the angle is 0, as before
assert(isequal(fcn_VSkel_polytopeFindVertexAngles([0 0; 3 1; 0 0], FigNum=-1), [0; 0]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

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
%  |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
