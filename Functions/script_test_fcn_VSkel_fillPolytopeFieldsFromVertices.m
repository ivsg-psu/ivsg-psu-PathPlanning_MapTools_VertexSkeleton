% script_test_fcn_VSkel_fillPolytopeFieldsFromVertices.m
% tests fcn_VSkel_fillPolytopeFieldsFromVertices.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2021_07_02 by Sean Brennan
% - first write of script
%
% 2023_01_15 by Sean Brennan
% - added figure number
%
% 2025_04_29 by Sean Brennan
% - copied test script out of MapGen and into VSkel
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - moved to test script template v1.2 (VertexSkeleton W003, D019): DEMO,
%   % TEST, FAST, BUG and fail sections; 5-digit figure numbers; plots
%   % checked in the case's own figure, not gcf
%   % * The four old cases are kept: 1001 (the figure case) is DEMO 10001,
%   %   % 1004 (two polytopes) is TEST 20001, and the two cases without a
%   %   % figure, 1002 and 1003, are FAST 80001 and 80002
%   % * The header's file names were spelled "Verticies"; now they match
%   %   % the file. The old header's last separator line is dropped.

% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - added BUG cases 90001 (a non-convex shape prints nothing, W009) and
%   % 90002 (a clockwise shape's fields follow its turned vertices, B019)
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the function now takes IsNonconvex=... and FigNum=... (VertexSkeleton
%   % W006, D020): the DEMO call and FAST cases 80001 and 80002 use the
%   % new form; new TEST cases 20002 (old and new forms give the same
%   % results) and 20003 (an input given both ways is an error)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST cases for lines no test ran (coverage, VertexSkeleton W014):
%   % 20004 (a structure without a vertices field is an error) and 20005 (a
%   % repeated corner is an error: its vertices are set to NaN, which the
%   % centroid function's input check refuses)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - B028 fixed: TEST case 20005 now expects a degenerate polytope (NaN
%   % fields), not an error; new BUG case 90003 keeps the fix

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

%% DEMO case: Fill the fields of one triangle
figNum = 10001;
titleString = sprintf('DEMO case: Fill the fields of one triangle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The polytope: a structure whose vertices field lists its corners in
% order, one row per corner, columns x and y, with the first corner
% repeated at the end to close it
clear polytopes
polytopes(1).vertices = [0 0; 4 2; 2 4; 0 0];

% Whether the polytope may be non-convex (0 = it is convex)
isNonconvex = 0;

% The call, exactly as you would type it:
%   polytopes   - the polytope structure, with only vertices filled in
%   IsNonconvex - 0 for a convex polytope, 1 if it may be non-convex
%                 (omit it for 0)
%   FigNum      - the figure to plot into (omit it for no plot)
polytopes = fcn_VSkel_fillPolytopeFieldsFromVertices(polytopes, IsNonconvex=isNonconvex, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(isequal(polytopes.vertices,[0,0;4,2;2,4;0,0]));
assert(isequal(polytopes.xv,[0,4,2]));
assert(isequal(polytopes.yv,[0,2,4]));
assert(isequal(round(polytopes.distances,4),[4.4721;2.8284;4.4721]));
assert(isequal(polytopes.mean,[2,2]));
assert(isequal(polytopes.area,6));
assert(isequal(round(polytopes.max_radius,4),2.8284));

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

%% TEST case: Two polytopes
figNum = 20001;
titleString = sprintf('TEST case: Two polytopes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear polytopes
polytopes(1).vertices = [0 0; 4 2; 2 4; 0 0];
polytopes(2).vertices = [10 10; 14 21; 12 41; 10 10];
is_nonconvex = 0;

polytopes = fcn_VSkel_fillPolytopeFieldsFromVertices(polytopes, (is_nonconvex), (figNum)); %#ok<NASGU>

sgtitle(figHandle, titleString, 'Interpreter','none');

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Old positional and new Name=Value calls give the same results
figNum = 20002;
titleString = sprintf('TEST case: Old positional and new Name=Value calls give the same results');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The cost field is a random number, so the random number generator is
% put back to the same state before each call: then every field, cost
% included, must match
rngState = rng;

% A convex triangle, given no options, then empty options, then fast mode
clear polytopes
polytopes(1).vertices = [0 0; 4 2; 2 4; 0 0];
rng(rngState); filledNone = fcn_VSkel_fillPolytopeFieldsFromVertices(polytopes);
rng(rngState); filledOld  = fcn_VSkel_fillPolytopeFieldsFromVertices(polytopes, [], []);
rng(rngState); filledNew  = fcn_VSkel_fillPolytopeFieldsFromVertices(polytopes, IsNonconvex=[], FigNum=[]);
assert(isequal(filledOld,filledNew,filledNone));
rng(rngState); filledOld  = fcn_VSkel_fillPolytopeFieldsFromVertices(polytopes, 0, -1);
rng(rngState); filledNew  = fcn_VSkel_fillPolytopeFieldsFromVertices(polytopes, IsNonconvex=0, FigNum=-1);
assert(isequal(filledOld,filledNew,filledNone));

% A non-convex L shape: allowed with is_nonconvex = 1, both ways
clear polytopes
polytopes(1).vertices = [0 0; 4 0; 4 1; 1 1; 1 4; 0 4; 0 0];
rng(rngState); filledOld = fcn_VSkel_fillPolytopeFieldsFromVertices(polytopes, 1);
rng(rngState); filledNew = fcn_VSkel_fillPolytopeFieldsFromVertices(polytopes, IsNonconvex=1);
assert(isequal(filledOld,filledNew));
rng(rngState); filledOld = fcn_VSkel_fillPolytopeFieldsFromVertices(polytopes, 1, -1);
rng(rngState); filledNew = fcn_VSkel_fillPolytopeFieldsFromVertices(polytopes, IsNonconvex=1, FigNum=-1);
assert(isequal(filledOld,filledNew));

% ... and an error without it, both ways (evalc keeps the printed
% vertices and angles out of the test output)
flag_errored = false;
try
    evalc('fcn_VSkel_fillPolytopeFieldsFromVertices(polytopes, 0, []);');
catch
    flag_errored = true;
end
assert(flag_errored);
flag_errored = false;
try
    evalc('fcn_VSkel_fillPolytopeFieldsFromVertices(polytopes, IsNonconvex=0);');
catch
    flag_errored = true;
end
assert(flag_errored);

% With a figure: both forms plot into the figure given
clear polytopes
polytopes(1).vertices = [0 0; 4 2; 2 4; 0 0];
rng(rngState); filledOld = fcn_VSkel_fillPolytopeFieldsFromVertices(polytopes, 0, figNum);
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(findobj(figHandle,'Type','axes')));
close(figHandle);
rng(rngState); filledNew = fcn_VSkel_fillPolytopeFieldsFromVertices(polytopes, IsNonconvex=0, FigNum=figNum);
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(findobj(figHandle,'Type','axes')));
close(figHandle);
assert(isequal(filledOld,filledNew,filledNone));

%% TEST case: An input given both ways is an error
figNum = 20003;
titleString = sprintf('TEST case: An input given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

clear polytopes
polytopes(1).vertices = [0 0; 4 2; 2 4; 0 0];

% The non-convex flag given as the old positional input AND as IsNonconvex.
% The error must be the function's own "given twice" error, not some
% other one.
flag_errored = false;
try
    fcn_VSkel_fillPolytopeFieldsFromVertices(polytopes, 0, IsNonconvex=0);
catch ME
    flag_errored = contains(ME.message,'given twice');
end
assert(flag_errored);

% The figure number given as the old positional input AND as FigNum
flag_errored = false;
try
    fcn_VSkel_fillPolytopeFieldsFromVertices(polytopes, 0, figNum, FigNum=figNum);
catch ME
    flag_errored = contains(ME.message,'given twice');
end
assert(flag_errored);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A structure without a vertices field is an error
figNum = 20004;
titleString = sprintf('TEST case: A structure without a vertices field is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

clear polytopes
polytopes(1).corners = [0 0; 4 2; 2 4; 0 0]; % the wrong field name
flag_errored = false;
try
    fcn_VSkel_fillPolytopeFieldsFromVertices(polytopes, FigNum=[]);
catch ME
    flag_errored = contains(ME.message,'vertices was not found');
end
assert(flag_errored);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A repeated corner gives a degenerate polytope
% A corner given twice in a row makes an edge of no length, whose angle is
% NaN. The function marks the polytope as degenerate: its vertices, mean,
% area and radii are NaN. (Until B028 was fixed this was an error; BUG
% case 90003 below keeps that fix.)
figNum = 20005;
titleString = sprintf('TEST case: A repeated corner gives a degenerate polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

clear polytopes
polytopes(1).vertices = [0 0; 4 0; 4 0; 0 4; 0 0]; % (4,0) twice
filledPolytopes = fcn_VSkel_fillPolytopeFieldsFromVertices(polytopes, FigNum=[]);
assert(all(isnan(filledPolytopes(1).vertices),'all'));
assert(isequal(size(filledPolytopes(1).vertices),[5 2]));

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

clear polytopes
polytopes(1).vertices = [0 0; 4 2; 2 4; 0 0];
is_nonconvex = 0;

polytopes = fcn_VSkel_fillPolytopeFieldsFromVertices(polytopes, IsNonconvex=is_nonconvex, FigNum=[]);

assert(isequal(polytopes.vertices,[0,0;4,2;2,4;0,0]));
assert(isequal(polytopes.xv,[0,4,2]));
assert(isequal(polytopes.yv,[0,2,4]));
assert(isequal(round(polytopes.distances,4),[4.4721;2.8284;4.4721]));
assert(isequal(polytopes.mean,[2,2]));
assert(isequal(polytopes.area,6));
assert(isequal(round(polytopes.max_radius,4),2.8284));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

clear polytopes
polytopes(1).vertices = [0 0; 4 2; 2 4; 0 0];
is_nonconvex = 0;

polytopes = fcn_VSkel_fillPolytopeFieldsFromVertices(polytopes, IsNonconvex=is_nonconvex, FigNum=-1);

assert(isequal(polytopes.vertices,[0,0;4,2;2,4;0,0]));
assert(isequal(polytopes.xv,[0,4,2]));
assert(isequal(polytopes.yv,[0,2,4]));
assert(isequal(round(polytopes.distances,4),[4.4721;2.8284;4.4721]));
assert(isequal(polytopes.mean,[2,2]));
assert(isequal(polytopes.area,6));
assert(isequal(round(polytopes.max_radius,4),2.8284));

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

%% BUG case 90001: a non-convex shape prints nothing (VertexSkeleton W009)
% With is_nonconvex = 1, a non-convex shape is allowed, so the function
% must not print its vertices and angles (it did, on every call).
figNum = 90001;
titleString = sprintf('BUG case 90001: a non-convex shape prints nothing');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

clear polytopes
polytopes(1).vertices = [0 0; 4 0; 4 1; 1 1; 1 4; 0 4; 0 0]; %#ok<STRNU> % an L shape (used inside evalc)
printedText = evalc('fcn_VSkel_fillPolytopeFieldsFromVertices(polytopes, 1, []);');
assert(isempty(printedText));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% BUG case 90002: a clockwise shape's fields follow its turned vertices (VertexSkeleton B019)
% The function turns a clockwise shape counter-clockwise; xv and yv must
% then list the turned vertices (they listed the input's).
figNum = 90002;
titleString = sprintf('BUG case 90002: a clockwise shape''s fields follow its turned vertices');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

clear polytopes
polytopes(1).vertices = [0 0; 0 1; 1 1; 1 0; 0 0]; % a unit square, clockwise
filledPolytopes = fcn_VSkel_fillPolytopeFieldsFromVertices(polytopes, 0, []);
assert(isequal(filledPolytopes(1).vertices, [0 0; 1 0; 1 1; 0 1; 0 0]));
assert(isequal(filledPolytopes(1).xv, [0 1 1 0]));
assert(isequal(filledPolytopes(1).yv, [0 0 1 1]));
assert(abs(filledPolytopes(1).area - 1)<1E-12);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% BUG case 90003: a repeated corner is filled, not an error (VertexSkeleton B028)
% The degenerate branch set the vertices to NaN, then called
% fcn_VSkel_polytopeCentroidAndArea, whose input check refuses NaN, so the
% call always ended in an error. Now the polytope comes back with NaN fields.
figNum = 90003;
titleString = sprintf('BUG case 90003: a repeated corner is filled, not an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

clear polytopes
polytopes(1).vertices = [0 0; 4 0; 4 0; 0 4; 0 0]; % (4,0) twice
polytopes(2).vertices = [0 0; 1 0; 1 1; 0 1; 0 0]; % a unit square, after it
filledPolytopes = fcn_VSkel_fillPolytopeFieldsFromVertices(polytopes, FigNum=[]);
assert(all(isnan(filledPolytopes(1).mean)));
assert(isnan(filledPolytopes(1).area));
assert(isnan(filledPolytopes(1).max_radius));
% The good polytope after it is still filled
assert(abs(filledPolytopes(2).area - 1)<1E-12);
assert(isequal(filledPolytopes(2).mean,[0.5 0.5]));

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
