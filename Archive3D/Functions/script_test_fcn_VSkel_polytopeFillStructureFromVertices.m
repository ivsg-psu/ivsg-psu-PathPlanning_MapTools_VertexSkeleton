% script_test_fcn_VSkel_polytopeFillStructureFromVertices.m
% tests fcn_VSkel_polytopeFillStructureFromVertices.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2025_05_24 by Sean Brennan
% - first written by S. Brennan
%
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - case 2005 checks the sizes of the function's output; it checked unit
%   % normal vectors, which this function does not give (VertexSkeleton
%   % B018)
% - added BUG case 90001: a polygon that repeats its first vertex at the
%   % end (VertexSkeleton B016)
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - moved to test script template v1.2 (VertexSkeleton W003, D019): DEMO,
%   % TEST, FAST, BUG and fail sections; 5-digit figure numbers; plots
%   % checked in the case's own figure, not gcf
%   % * Old cases 0001 and 0003 are DEMO 10001 and 10002
%   % * The 2D cases 1001 and 1002 are TEST 20001 and 20002; the 3D cases
%   %   % 3001, 2002 (the cube), 2002 (the square pyramid, which shared the
%   %   % cube's number), 2003, 2004 and 2005 are TEST 20003 to 20008
%   % * The fast mode cases 9901, 9902, 9903 are FAST 80001 to 80003
%   % * BUG case 90001 is kept as it was; it now starts with its figure
%   %   % number like the other cases
%   % * The commented-out 3D patch example stays commented out, above
%   %   % TEST case 20003
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the function now takes FigNum=... (VertexSkeleton W006, D020): the
%   % DEMO calls and FAST cases 80001 and 80002 use the new form; new TEST
%   % cases 20009 (old and new forms give the same results) and 20010 (the
%   % figure number given both ways is an error)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new BUG case 90002: face colours do not depend on the current figure
%   % (VertexSkeleton B031)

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

%% DEMO case: Multiple 2D polytopes
figNum = 10001;
titleString = sprintf('DEMO case: Multiple 2D polytopes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The polytopes: a cell array with one polytope per cell, each an N-by-2
% list of its corners, one row per corner, columns x and y
clear vertices
vertices{1} = [0 0; 1 0; 1 1];
vertices{2} = [2 2; 3 4; 1 5];

% The call, exactly as you would type it:
%   vertices - the corners of each polytope, defined above
%   FigNum   - the figure to plot into (omit it for no plot)
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(isstruct(polytopeStructure));

% Make sure plot opened up: this case's figure has axes in it. (Do not
% check gcf: in hidden runs MATLAB can make an earlier figure current.)
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: Merged edges in 2D
figNum = 10002;
titleString = sprintf('DEMO case: Merged edges in 2D');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Two triangles that share the edge from (0,0) to (1,1)
clear vertices
vertices{1} = [0 0; 1 0; 1 1];
vertices{2} = [0 0; 1 1; 0 1];

% The call, exactly as you would type it:
%   vertices - the corners of each polytope, defined above
%   FigNum   - the figure to plot into (omit it for no plot)
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(isstruct(polytopeStructure));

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

% Cases in 2D: 20001 and 20002

%% TEST case: Single 2D polytope with 3 vertices
figNum = 20001;
titleString = sprintf('TEST case: Single 2D polytope with 3 vertices');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Call the function
vertices = [0 0; 1 0; 1 1];
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(polytopeStructure));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Multiple 2D polytopes
figNum = 20002;
titleString = sprintf('TEST case: Multiple 2D polytopes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Call the function
clear vertices
vertices{1} = [0 0; 1 0; 1 1];
vertices{2} = [2 2; 3 4; 1 5];
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(polytopeStructure));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


% Cases in 3D: 20003 to 20008

% % Works in 3D also
% clear poly
% poly.Vertices = [0 0 0; 1 0 1; 1 1 0; 2 2 0; 3 2 0; 4 3 5];
% poly.Faces = [1 2; 2 3; 3 1; 4 5; 5 6; 6 4];
% poly.FaceVertexCData = [0; 1; 0.5];
% poly.FaceColor = 'none'; % flat
% poly.EdgeColor = 'flat';
% vertexNumbering = (1:length(poly.Vertices(:,1)))';
% colorIndices = mod(vertexNumbering-1,length(colorOrdering(:,1)))+1;
% poly.FaceVertexCData = colorOrdering(colorIndices,:);
% poly.LineWidth = 2;
% patch(poly);

%% TEST case: Two triangles in 3D
figNum = 20003;
titleString = sprintf('TEST case: Two triangles in 3D');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Call the function
clear vertices
vertices{1} = [0 0 0; 1 0 1; 1 1 0];
vertices{2} = [2 2 0; 3 2 0; 4 3 5];
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(polytopeStructure));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: 3D polytope (cube)
figNum = 20004;
titleString = sprintf('TEST case: 3D polytope (cube)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The following is motivated by a square cube. It has 6
% external faces, and each vertex connects 3 faces.
clear vertices
vertices{1} = flipud([0 0 0; 0 1 0; 1 1 0; 1 0 0])*5;  % Bottom XY face
vertices{2} = flipud([0 0 0; 0 0 1; 0 1 1; 0 1 0])*5;  % Bottom YZ face
vertices{3} = flipud([0 0 0; 1 0 0; 1 0 1; 0 0 1])*5;  % Bottom XZ face
vertices{4} = flipud([1 1 1; 0 1 1; 0 0 1; 1 0 1])*5;  % Top XY face
vertices{5} = flipud([1 1 1; 1 0 1; 1 0 0; 1 1 0])*5;  % Top YZ face
vertices{6} = flipud([1 1 1; 1 1 0; 0 1 0; 0 1 1])*5;  % Top XZ face

% Call the function
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(polytopeStructure));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: 3D polytope (square bottom pyramid)
%                    V5
%                   /=\\
%                  /===\ \
%                 /=====\' \
%                /=======\'' \
%               /=========\ ' '\
%              /===========\''   \
%             /=============\ ' '  \
%            /===============\  F3'  \
%           /=======F2 =======\' ' ' ' \
%          /===================\' ' '  ' \
%         /=====================\' '   ' ' V3
%        /=======================\  '   ' /
%       /=========================\   ' /
%      /===========================\'  /
%     V1============================V2
%

figNum = 20005;
titleString = sprintf('TEST case: 3D polytope (square bottom pyramid)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear vertices
vertices{1} = flipud([0 0 0; 0 2 0; 2 2 0; 2 0 0])*5;  % Bottom XY face
vertices{2} = flipud([0 0 0; 2 0 0; 1 1 2])*5;         % front face
vertices{3} = flipud([2 0 0; 2 2 0; 1 1 2])*5;         % right face
vertices{4} = flipud([2 2 0; 0 2 0; 1 1 2])*5;         % back face
vertices{5} = flipud([0 2 0; 0 0 0; 1 1 2])*5;         % left face

% Call the function
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(polytopeStructure));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: 3D polytope (triangular base pyramid)
%                  3
%                 / \ >
%                /   \  >
%               / (3) \   >
%              /    1  \ 2 < > 4
%             /      <  \   /
%            /   <  (4)  \ /
%           1-<-----------2
%
%
% Correct answer should be:
% 1     2     3     4

figNum = 20006;
titleString = sprintf('TEST case: 3D polytope (triangular base pyramid)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear vertices
vertices{1} = flipud([0 0 0; 1 1 0; 2 0 0])*5;    % Bottom XY face
vertices{2} = flipud([0 0 0; 2 0 0; 1 0.5 2])*5;  % front face
vertices{3} = flipud([2 0 0; 1 1 0; 1 0.5 2])*5;  % right face
vertices{4} = flipud([1 1 0; 0 0 0; 1 0.5 2])*5;  % left face

% Call the function
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(polytopeStructure));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: 3D polytope (cube created by adjacent faces)
figNum = 20007;
titleString = sprintf('TEST case: 3D polytope (cube created by adjacent faces)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The following is motivated by a square cube. It has 6
% external faces, and each vertex connects 3 faces.
clear vertices
vertices{1} = flipud([0 0 0; 0 1 0; 1 1 0])*5;  % Bottom XY face (1 of 2)
vertices{2} = flipud([0 0 0; 1 1 0; 1 0 0])*5;  % Bottom XY face (2 of 2)
vertices{3} = flipud([0 0 0; 0 0 1; 0 1 1; 0 1 0])*5;  % Bottom YZ face
vertices{4} = flipud([0 0 0; 1 0 0; 1 0 1; 0 0 1])*5;  % Bottom XZ face
vertices{5} = flipud([1 1 1; 0 1 1; 0 0 1; 1 0 1])*5;  % Top XY face
vertices{6} = flipud([1 1 1; 1 0 1; 1 0 0; 1 1 0])*5;  % Top YZ face
vertices{7} = flipud([1 1 1; 1 1 0; 0 1 0; 0 1 1])*5;  % Top XZ face

% Call the function
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(polytopeStructure));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: 3D polytope (square bottom pyramid cut into cube, requiring point insertion)
%                    V5
%                   /=\\
%                  /===\ \
%                 /=====\' \
%                /=======\'' \
%               /=========\ ' '\
%              /===========\''   \
%             /=============\ ' '  \
%            /===============\  F3'  \
%           /=======F2 =======\' ' ' ' \
%          /===================\' ' '  ' \
%         /=====================\' '   ' ' V3
%        /=======================\  '   ' /
%       /=========================\   ' /
%      /===========================\'  /
%     V1============================V2
%

figNum = 20008;
titleString = sprintf('TEST case: 3D polytope (square bottom pyramid cut into cube, requiring point insertion)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear vertices
% vertices{1} = flipud([0 0 0; 0 2 0; 2 2 0; 2 0 0])*5;  % Pyramid bottom XY face
vertices{1} = ([0 0 0; 2 0 0; 1 1 2])*5;         % Pyramid front face
vertices{2} = ([2 0 0; 2 2 0; 1 1 2])*5;         % Pyramid right face
vertices{3} = ([2 2 0; 0 2 0; 1 1 2])*5;         % Pyramid back face
vertices{4} = ([0 2 0; 0 0 0; 1 1 2])*5;         % Pyramid left face

vertices{5} = flipud([0 0 0; 0 0 1; 0 1 1; 0 1 0])*10;  % Cube bottom YZ face
vertices{6} = flipud([0 0 0; 1 0 0; 1 0 1; 0 0 1])*10;  % Cube bottom XZ face
vertices{7} = flipud([1 1 1; 0 1 1; 0 0 1; 1 0 1])*10;  % Cube top XY face
vertices{8} = flipud([1 1 1; 1 0 1; 1 0 0; 1 1 0])*10;  % Cube top YZ face
vertices{9} = flipud([1 1 1; 1 1 0; 0 1 0; 0 1 1])*10;  % Cube top XZ face

% Call the function
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(polytopeStructure));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

% Check the sizes, counted by hand: 8 cube corners and the pyramid's top
% make 9 vertices (the pyramid's base corners are cube corners); 4 pyramid
% sides and 5 cube sides make 9 faces, the largest with 4 corners
assert(isequal(size(polytopeStructure.polyPatch.Vertices),[9 3]));
assert(isequal(size(polytopeStructure.polyPatch.Faces),[9 4]));
assert(length(polytopeStructure.subPolyPatch)==9);

%% TEST case: Old positional and new Name=Value calls give the same results
figNum = 20009;
titleString = sprintf('TEST case: Old positional and new Name=Value calls give the same results');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

clear vertices
vertices{1} = [0 0; 1 0; 1 1];
vertices{2} = [2 2; 3 4; 1 5];

% No figure number at all, empty, and fast mode, each both ways
structureNone = fcn_VSkel_polytopeFillStructureFromVertices(vertices);
structureOld  = fcn_VSkel_polytopeFillStructureFromVertices(vertices, []);
structureNew  = fcn_VSkel_polytopeFillStructureFromVertices(vertices, FigNum=[]);
assert(isequal(structureOld,structureNew,structureNone));
structureOld  = fcn_VSkel_polytopeFillStructureFromVertices(vertices, -1);
structureNew  = fcn_VSkel_polytopeFillStructureFromVertices(vertices, FigNum=-1);
assert(isequal(structureOld,structureNew,structureNone));

% With a figure: both forms plot into the figure given
structureOld = fcn_VSkel_polytopeFillStructureFromVertices(vertices, figNum);
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(findobj(figHandle,'Type','axes')));
close(figHandle);
structureNew = fcn_VSkel_polytopeFillStructureFromVertices(vertices, FigNum=figNum);
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(findobj(figHandle,'Type','axes')));
close(figHandle);
assert(isequal(structureOld,structureNew,structureNone));

%% TEST case: An input given both ways is an error
figNum = 20010;
titleString = sprintf('TEST case: An input given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The figure number given as the old positional input AND as FigNum. The
% error must be the function's own "given twice" error, not some other one.
flag_errored = false;
try
    fcn_VSkel_polytopeFillStructureFromVertices([0 0; 1 0; 1 1], figNum, FigNum=figNum);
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

% Call the function
clear vertices
vertices{1} = [0 0; 1 0; 1 1];
vertices{2} = [2 2; 3 4; 1 5];
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, FigNum=[]);

% Check variable types
assert(isstruct(polytopeStructure));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Call the function
clear vertices
vertices{1} = [0 0; 1 0; 1 1];
vertices{2} = [2 2; 3 4; 1 5];
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, FigNum=-1);

% Check variable types
assert(isstruct(polytopeStructure));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 100;

% The polytopes used for the timing
clear vertices
vertices{1} = [0 0; 1 0; 1 1];
vertices{2} = [2 2; 3 4; 1 5];

% Normal mode
tic;
for ith_test = 1:Niterations
    % Call the function (only the time matters here, not the result)
    polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, ([])); %#ok<NASGU>
end
slow_method = toc;

% Fast mode, figNum=-1
tic;
for ith_test = 1:Niterations
    % Call the function (only the time matters here, not the result)
    polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1)); %#ok<NASGU>
end
fast_method = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% Plot results as bar chart
figure(373737);
clf;
X = categorical({'Normal mode','Fast mode'});
X = reordercats(X,{'Normal mode','Fast mode'}); % Forces bars to appear in this exact order, not alphabetized
Y = [slow_method fast_method ]*1000/Niterations;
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
% Cases that once failed, kept so the bug cannot come back unseen.

% close all;

%% BUG case 90001: the first vertex repeated at the end (VertexSkeleton B016)
% The repeated vertex used to be kept as an extra vertex that no face uses.
% It must be listed only once, for a triangle and for a single point.
figNum = 90001;
titleString = sprintf('BUG case: the first vertex repeated at the end (VertexSkeleton B016)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

clear vertices
vertices{1} = [0 0; 1 0; 1 1; 0 0];
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
assert(isequal(polytopeStructure.polyPatch.Vertices,[0 0; 1 0; 1 1]));

polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices([0 2; 0 2], (-1));
assert(isequal(polytopeStructure.polyPatch.Vertices,[0 2]));

%% BUG case 90002: face colours do not depend on the current figure (VertexSkeleton B031)
% The colours came from lines with no input, whose length is that of the
% current figure's colour map. With a current figure whose colour map has
% only 2 rows, the third polytope got the first colour again. Each of three
% polytopes must get its own colour, the first three of lines.
figNum = 90002;
titleString = sprintf('BUG case: face colours do not depend on the current figure (VertexSkeleton B031)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A hidden figure with a 2-row colour map, made current (for automatic
% testing only)
otherFigure = figure('Visible','off');
colormap(otherFigure, [0 0 0; 1 1 1]);

clear vertices
vertices{1} = [0 0; 1 0; 1 1];
vertices{2} = [2 0; 3 0; 3 1];
vertices{3} = [4 0; 5 0; 5 1];
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
close(otherFigure);

expectedColours = lines(7);
assert(isequal(polytopeStructure.polyPatch.FaceVertexCData, expectedColours(1:3,:)));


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
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
