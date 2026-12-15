% script_test_fcn_VSkel_polytopeFindUnitDirectionVectors.m
% tests fcn_VSkel_polytopeFindUnitDirectionVectors.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2022_02_15 by Sean Brennan
% - first written by S. Brennan
%
% 2025_04_29 by Sean Brennan
% - updated main script for VSkel library implementation
%
% 2025_05_03 by Sean Brennan
% - updated main script to separate demonstration examples, basic
%   % examples, and fast tests
%
% 2025_05_14 by Sean Brennan
% - added case where calcualtions can include line segments
%
% 2025_05_14 by Sean Brennan
% - added case where calculations can include one point
%
% 2025_10_02 by Sean Brennan
% - commented out unfinished case
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - added BUG cases 90001 and 90002: the 2D form (closed vertex matrix)
%   % of the function (VertexSkeleton B001, D008)
%
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - added BUG cases 90003 to 90005: a cell array of vertex matrices,
%   % polygons that share vertices, and a vertex on a straight wall
%   % (VertexSkeleton B014, B015, B017)
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - moved to test script template v1.2 (VertexSkeleton W003, D019): DEMO,
%   % TEST, FAST, BUG and fail sections; 5-digit figure numbers; plots
%   % checked in the case's own figure, not gcf
%   % * Demonstration case 1 (old figure 1) is DEMO 10001
%   % * The 2D basic cases (old 1001 to 1008) are TEST 20001 to 20008,
%   %   % the enclosing case (old 2001) is TEST 20009, and the 3D cases
%   %   % (old 3001 to 3008) are TEST 20010 to 20017. The unfinished 3D
%   %   % case (old 3009) stays commented out, as TEST 20018
%   % * The fast mode cases (old 9901 to 9903) are FAST 80001 to 80003
%   % * BUG cases 90001 to 90005 keep their numbers, inputs and checks;
%   %   % each now has the standard first lines (figure number, title),
%   %   % 90003 and 90004 also check their own figure has axes, and an
%   %   % unneeded Code Analyzer suppression in 90004 is removed
%   % * No case is dropped; the speed loops mark their unused outputs for
%   %   % the Code Analyzer

% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - added BUG case 90006: a structure's projection vectors have length 1
%   % (W009)
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the function takes Name=Value options (VertexSkeleton W006, D020): the
%   % DEMO case and FAST cases 80001 and 80002 use FigNum=...; new TEST
%   % cases 20019 (the old positional and new Name=Value calls give the
%   % same results, for a vertex matrix, a cell array and a structure) and
%   % 20020 (giving the figure number both ways is an error). BUG case
%   % 90004's unused projection-vector output is marked for the Code
%   % Analyzer
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST case 20021 for error lines no test ran (coverage,
%   % VertexSkeleton W014): a 3-column vertex matrix, a structure vertex in
%   % no polygon, and an edge of no length are errors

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

%% DEMO case: Unit direction vectors of two 2D triangles
figNum = 10001;
titleString = sprintf('DEMO case: Unit direction vectors of two 2D triangles');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The shapes: one cell per polytope, each holding its corners in order,
% one row per corner, columns x and y
clear vertices
vertices{1} = [0 0; 1 0; 1 1]*5;
vertices{2} = [2 2; 3 4; 1 5]*5;

% Fill in the polytope structure from the corners (-1: no plot, fast)
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));

% The call, exactly as you would type it:
%   polytopeStructure - the polytopes, defined above
%   FigNum            - the figure to plot into (leave it out for no plot)
[unit_normal_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
Nvertices = length(polytopeStructure.polyPatch.Vertices(:,1));

% Check variable types
assert(length(unit_normal_vectors(:,1)) == Nvertices);

assert(length(vector_direction_of_unit_cut(:,1)) == Nvertices);
assert(length(flag_vertexIsNonConvex(:,1)) == Nvertices);

% Check that all unit vectors are unit length
unit_normal_vectors_length = sum(unit_normal_vectors.^2,2).^0.5;
assert(all(abs(unit_normal_vectors_length - 1)<1E-10)==true);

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

% Basic testing examples in 2D

%% TEST case: Non-normal wall shrinking
figNum = 20001;
titleString = sprintf('TEST case: Non-normal wall shrinking');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% this polytope has a vertical wall
vertices = [0 0; 2 0; 1 2; 0 1]*5;
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
Nvertices = length(polytopeStructure.polyPatch.Vertices(:,1));

% Call the function
[unit_normal_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(length(unit_normal_vectors(:,1)) == Nvertices);

assert(length(vector_direction_of_unit_cut(:,1)) == Nvertices);
assert(length(flag_vertexIsNonConvex(:,1)) == Nvertices);

% Check that all unit vectors are unit length
unit_normal_vectors_length = sum(unit_normal_vectors.^2,2).^0.5;
assert(all(abs(unit_normal_vectors_length - 1)<1E-10)==true);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Square
figNum = 20002;
titleString = sprintf('TEST case: Square');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 1 0; 1 1; 0 1]*10;
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
Nvertices = length(polytopeStructure.polyPatch.Vertices(:,1));

% Call the function
[unit_normal_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(length(unit_normal_vectors(:,1)) == Nvertices);

assert(length(vector_direction_of_unit_cut(:,1)) == Nvertices);
assert(length(flag_vertexIsNonConvex(:,1)) == Nvertices);

% Check that all unit vectors are unit length
unit_normal_vectors_length = sum(unit_normal_vectors.^2,2).^0.5;
assert(all(abs(unit_normal_vectors_length - 1)<1E-10)==true);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Wide rectangle
figNum = 20003;
titleString = sprintf('TEST case: Wide rectangle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 1 0; 1 0.5; 0 0.5]*10;
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
Nvertices = length(polytopeStructure.polyPatch.Vertices(:,1));

% Call the function
[unit_normal_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(length(unit_normal_vectors(:,1)) == Nvertices);

assert(length(vector_direction_of_unit_cut(:,1)) == Nvertices);
assert(length(flag_vertexIsNonConvex(:,1)) == Nvertices);

% Check that all unit vectors are unit length
unit_normal_vectors_length = sum(unit_normal_vectors.^2,2).^0.5;
assert(all(abs(unit_normal_vectors_length - 1)<1E-10)==true);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Tall rectangle
figNum = 20004;
titleString = sprintf('TEST case: Tall rectangle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 0.5 0; 0.5 1; 0 1]*10;
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
Nvertices = length(polytopeStructure.polyPatch.Vertices(:,1));

% Call the function
[unit_normal_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(length(unit_normal_vectors(:,1)) == Nvertices);

assert(length(vector_direction_of_unit_cut(:,1)) == Nvertices);
assert(length(flag_vertexIsNonConvex(:,1)) == Nvertices);

% Check that all unit vectors are unit length
unit_normal_vectors_length = sum(unit_normal_vectors.^2,2).^0.5;
assert(all(abs(unit_normal_vectors_length - 1)<1E-10)==true);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Goofy polytope
figNum = 20005;
titleString = sprintf('TEST case: Goofy polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 10 0; 5 15; 4 17; 1 13; 0 5];
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
Nvertices = length(polytopeStructure.polyPatch.Vertices(:,1));

% Call the function
[unit_normal_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(length(unit_normal_vectors(:,1)) == Nvertices);

assert(length(vector_direction_of_unit_cut(:,1)) == Nvertices);
assert(length(flag_vertexIsNonConvex(:,1)) == Nvertices);

% Check that all unit vectors are unit length
unit_normal_vectors_length = sum(unit_normal_vectors.^2,2).^0.5;
assert(all(abs(unit_normal_vectors_length - 1)<1E-10)==true);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Non-convex 2D polytope
figNum = 20006;
titleString = sprintf('TEST case: Non-convex 2D polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% this polytope has a vertical wall
vertices = [0 0; 3 0; 5 5; 7  0; 10 0; 5 10; 0 5];
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
Nvertices = length(polytopeStructure.polyPatch.Vertices(:,1));

% Call the function
[unit_normal_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(length(unit_normal_vectors(:,1)) == Nvertices);

assert(length(vector_direction_of_unit_cut(:,1)) == Nvertices);
assert(length(flag_vertexIsNonConvex(:,1)) == Nvertices);

% Check that all unit vectors are unit length
unit_normal_vectors_length = sum(unit_normal_vectors.^2,2).^0.5;
assert(all(abs(unit_normal_vectors_length - 1)<1E-10)==true);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Line segments
figNum = 20007;
titleString = sprintf('TEST case: Line segments');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% each face of this polytope has only 2 points - e.g. it is a line segment
clear vertices
vertices{1} = [0 0; 4 0];
vertices{2} = [1 1; 1 5];

polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
Nvertices = length(polytopeStructure.polyPatch.Vertices(:,1));

% Call the function
[unit_normal_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(length(unit_normal_vectors(:,1)) == Nvertices);

assert(length(vector_direction_of_unit_cut(:,1)) == Nvertices);
assert(length(flag_vertexIsNonConvex(:,1)) == Nvertices);

% Check that all unit vectors are unit length
unit_normal_vectors_length = sum(unit_normal_vectors.^2,2).^0.5;
assert(all(abs(unit_normal_vectors_length - 1)<1E-10)==true);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Single points
figNum = 20008;
titleString = sprintf('TEST case: Single points');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% each face of this polytope has only 1 points - e.g. it is a degenerate line segment
clear vertices
vertices{1} = [4 0];
vertices{2} = [1 1];
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
Nvertices = length(polytopeStructure.polyPatch.Vertices(:,1));

% Call the function
[unit_normal_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(length(unit_normal_vectors(:,1)) == Nvertices);

assert(length(vector_direction_of_unit_cut(:,1)) == Nvertices);
assert(length(flag_vertexIsNonConvex(:,1)) == Nvertices);

% Check that the unit vectors are NOT all unit length (single points have
% no edges)
unit_normal_vectors_length = sum(unit_normal_vectors.^2,2).^0.5;
assert(all(abs(unit_normal_vectors_length - 1)<1E-10)==false);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

% Basic testing examples: enclosing 2D polytopes

%% TEST case: A rectangle inside a rectangle
figNum = 20009;
titleString = sprintf('TEST case: A rectangle inside a rectangle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% this polytope is a rectangle embedded within a rectangle
clear vertices;
vertices{1} = [-2 -2; 12 -2; 12 7; -2 7];
vertices{2} = flipud([2 2; 8 2; 8 3; 2 3]);
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
Nvertices = length(polytopeStructure.polyPatch.Vertices(:,1));

% Call the function
[unit_normal_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(length(unit_normal_vectors(:,1)) == Nvertices);

assert(length(vector_direction_of_unit_cut(:,1)) == Nvertices);
assert(length(flag_vertexIsNonConvex(:,1)) == Nvertices);

% Check that all unit vectors are unit length
unit_normal_vectors_length = sum(unit_normal_vectors.^2,2).^0.5;
assert(all(abs(unit_normal_vectors_length - 1)<1E-10)==true);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

% Basic testing examples in 3D

%% TEST case: 3D polytope (cube)
figNum = 20010;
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

polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, -1);
Nvertices = length(polytopeStructure.polyPatch.Vertices(:,1));

% Call the function
[unit_normal_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
Nfaces    = length(vertices);
assert(length(unit_normal_vectors(:,1)) == Nfaces);

assert(length(vector_direction_of_unit_cut(:,1)) == Nvertices);
assert(length(flag_vertexIsNonConvex(:,1)) == Nvertices);

% Check that all unit vectors are unit length
unit_normal_vectors_length = sum(unit_normal_vectors.^2,2).^0.5;
assert(all(abs(unit_normal_vectors_length - 1)<1E-10)==true);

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

figNum = 20011;
titleString = sprintf('TEST case: 3D polytope (square bottom pyramid)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear vertices
vertices{1} = flipud([0 0 0; 0 2 0; 2 2 0; 2 0 0])*5;  % Bottom XY face
vertices{2} = flipud([0 0 0; 2 0 0; 1 1 2])*5;         % front face
vertices{3} = flipud([2 0 0; 2 2 0; 1 1 2])*5;         % right face
vertices{4} = flipud([2 2 0; 0 2 0; 1 1 2])*5;         % back face
vertices{5} = flipud([0 2 0; 0 0 0; 1 1 2])*5;         % left face

polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, -1);
Nvertices = length(polytopeStructure.polyPatch.Vertices(:,1));

% Call the function
[unit_normal_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
Nfaces    = length(vertices);
assert(length(unit_normal_vectors(:,1)) == Nfaces);

assert(length(vector_direction_of_unit_cut(:,1)) == Nvertices);
assert(length(flag_vertexIsNonConvex(:,1)) == Nvertices);

% Check that all unit vectors are unit length
unit_normal_vectors_length = sum(unit_normal_vectors.^2,2).^0.5;
assert(all(abs(unit_normal_vectors_length - 1)<1E-10)==true);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: 3D polytope (triangular base pyramid)
%                  4
%                 / \ >
%                /   \  >
%               / (3) \   >
%              /    1  \ 2 < > 3
%             /      <  \   /
%            /   <  (4)  \ /
%           1-<-----------2
%
%
% Correct answer should be:
% 1     2     3     4

figNum = 20012;
titleString = sprintf('TEST case: 3D polytope (triangular base pyramid)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear vertices
vertices{1} = flipud([0 0 0; 1 1 0; 2 0 0])*5;    % Bottom XY face
vertices{2} = flipud([0 0 0; 2 0 0; 1 0.5 2])*5;  % front face
vertices{3} = flipud([2 0 0; 1 1 0; 1 0.5 2])*5;  % right face
vertices{4} = flipud([1 1 0; 0 0 0; 1 0.5 2])*5;  % left face


polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, -1);
Nvertices = length(polytopeStructure.polyPatch.Vertices(:,1));

% Call the function
[unit_normal_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
Nfaces    = length(vertices);
assert(length(unit_normal_vectors(:,1)) == Nfaces);

assert(length(vector_direction_of_unit_cut(:,1)) == Nvertices);
assert(length(flag_vertexIsNonConvex(:,1)) == Nvertices);

% Check that all unit vectors are unit length
unit_normal_vectors_length = sum(unit_normal_vectors.^2,2).^0.5;
assert(all(abs(unit_normal_vectors_length - 1)<1E-10)==true);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: 3D polytope (cube inside out)
figNum = 20013;
titleString = sprintf('TEST case: 3D polytope (cube inside out)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The following is motivated by a square cube. It has 6
% external faces, and each vertex connects 3 faces.
clear vertices
vertices{1} = ([0 0 0; 0 1 0; 1 1 0; 1 0 0])*5;  % Bottom XY face
vertices{2} = ([0 0 0; 0 0 1; 0 1 1; 0 1 0])*5;  % Bottom YZ face
vertices{3} = ([0 0 0; 1 0 0; 1 0 1; 0 0 1])*5;  % Bottom XZ face
vertices{4} = ([1 1 1; 0 1 1; 0 0 1; 1 0 1])*5;  % Top XY face
vertices{5} = ([1 1 1; 1 0 1; 1 0 0; 1 1 0])*5;  % Top YZ face
vertices{6} = ([1 1 1; 1 1 0; 0 1 0; 0 1 1])*5;  % Top XZ face

polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, -1);
Nvertices = length(polytopeStructure.polyPatch.Vertices(:,1));

% Call the function
[unit_normal_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
Nfaces    = length(vertices);
assert(length(unit_normal_vectors(:,1)) == Nfaces);

assert(length(vector_direction_of_unit_cut(:,1)) == Nvertices);
assert(length(flag_vertexIsNonConvex(:,1)) == Nvertices);

% Check that all unit vectors are unit length
unit_normal_vectors_length = sum(unit_normal_vectors.^2,2).^0.5;
assert(all(abs(unit_normal_vectors_length - 1)<1E-10)==true);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: 3D polytope (cube inside cube)
figNum = 20014;
titleString = sprintf('TEST case: 3D polytope (cube inside cube)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The following is motivated by a square cube. It has 6
% external faces, and each vertex connects 3 faces.
clear vertices
vertices{1} = ([0 0 0; 0 1 0; 1 1 0; 1 0 0])*5 + ones(4,1)*[2.5 2.5 2.5];  % Bottom XY face
vertices{2} = ([0 0 0; 0 0 1; 0 1 1; 0 1 0])*5 + ones(4,1)*[2.5 2.5 2.5];  % Bottom YZ face
vertices{3} = ([0 0 0; 1 0 0; 1 0 1; 0 0 1])*5 + ones(4,1)*[2.5 2.5 2.5];  % Bottom XZ face
vertices{4} = ([1 1 1; 0 1 1; 0 0 1; 1 0 1])*5 + ones(4,1)*[2.5 2.5 2.5];  % Top XY face
vertices{5} = ([1 1 1; 1 0 1; 1 0 0; 1 1 0])*5 + ones(4,1)*[2.5 2.5 2.5];  % Top YZ face
vertices{6} = ([1 1 1; 1 1 0; 0 1 0; 0 1 1])*5 + ones(4,1)*[2.5 2.5 2.5];  % Top XZ face
vertices{7} = flipud([0 0 0; 0 1 0; 1 1 0; 1 0 0])*10;  % Bottom XY face
vertices{8} = flipud([0 0 0; 0 0 1; 0 1 1; 0 1 0])*10;  % Bottom YZ face
vertices{9} = flipud([0 0 0; 1 0 0; 1 0 1; 0 0 1])*10;  % Bottom XZ face
vertices{10} = flipud([1 1 1; 0 1 1; 0 0 1; 1 0 1])*10;  % Top XY face
vertices{11} = flipud([1 1 1; 1 0 1; 1 0 0; 1 1 0])*10;  % Top YZ face
vertices{12} = flipud([1 1 1; 1 1 0; 0 1 0; 0 1 1])*10;  % Top XZ face

polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, -1);
Nvertices = length(polytopeStructure.polyPatch.Vertices(:,1));

% Call the function
[unit_normal_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
Nfaces    = length(vertices);
assert(length(unit_normal_vectors(:,1)) == Nfaces);

assert(length(vector_direction_of_unit_cut(:,1)) == Nvertices);
assert(length(flag_vertexIsNonConvex(:,1)) == Nvertices);

% Check that all unit vectors are unit length
unit_normal_vectors_length = sum(unit_normal_vectors.^2,2).^0.5;
assert(all(abs(unit_normal_vectors_length - 1)<1E-10)==true);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: 3D polytope (cube created by adjacent faces)
figNum = 20015;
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

polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, -1);
Nvertices = length(polytopeStructure.polyPatch.Vertices(:,1));

% Call the function
[unit_normal_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
Nfaces    = length(vertices);
assert(length(unit_normal_vectors(:,1)) == Nfaces);

assert(length(vector_direction_of_unit_cut(:,1)) == Nvertices);
assert(length(flag_vertexIsNonConvex(:,1)) == Nvertices);

% Check that all unit vectors are unit length
unit_normal_vectors_length = sum(unit_normal_vectors.^2,2).^0.5;
assert(all(abs(unit_normal_vectors_length - 1)<1E-10)==true);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: 3D polytope (shape created by adjoint patches)
figNum = 20016;
titleString = sprintf('TEST case: 3D polytope (shape created by adjoint patches)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The following is motivated by a square cube. It has 6
% external faces, and each vertex connects 3 faces.
clear vertices
vertices = cell(6,1);
vertices{1} = ([0 0 0; 10 0 0; 10 10 0; 0 10 0]);  % Bottom XY face
vertices{2} = ([10 0 0; 7.5 0 2.5; 7.5 10 2.5; 10 10 0]);  % Right YZ face on base of bottom
vertices{3} = ([2.5 0 2.5; 2.5 10 2.5; 7.5 10 2.5; 7.5 0 2.5]);  % Top XY face on base of bottom
vertices{4} = ([2.5 0 2.5; 0 0 0; 0 10 0; 2.5 10 2.5]);  % Left YZ face on inset of bottom
vertices{5} = ([0 0 0; 2.5 0 2.5; 7.5 0 2.5; 10 0 0]);  % Front XZ of bottom
vertices{6} = ([0 10 0; 10 10 0; 7.5 10 2.5; 2.5 10 2.5]);  % Front XZ of bottom

% Generate the next side by rotation
% Define the angle of rotation in degrees
angle = 90; % Rotate by 45 degrees

% Convert angle to radians
theta = deg2rad(angle);

% Create the rotation matrix for rotation about the y-axis
R = [cos(theta) 0 sin(theta);
     0         1 0;
     -sin(theta) 0 cos(theta)];

rotatedPoints = cell(length(vertices),1);
for ith_face = 1:length(vertices)
    points = vertices{ith_face};
    Npoints = length(points(:,1));
    points_shifted = points - ones(Npoints,1)*[5 0 5];

    % Rotate the points
    rotated_shifted_points = (R * points_shifted')'; % Transpose for matrix multiplication

    rotatedPoints{ith_face} = rotated_shifted_points + ones(Npoints,1)*[5 0 5];
end

full_vertices = [vertices; rotatedPoints];

polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(full_vertices, -1);
Nvertices = length(polytopeStructure.polyPatch.Vertices(:,1));

% Call the function
[unit_normal_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
Nfaces    = length(full_vertices);
assert(length(unit_normal_vectors(:,1)) == Nfaces);

assert(length(vector_direction_of_unit_cut(:,1)) == Nvertices);
assert(length(flag_vertexIsNonConvex(:,1)) == Nvertices);

% Check that all unit vectors are unit length
unit_normal_vectors_length = sum(unit_normal_vectors.^2,2).^0.5;
assert(all(abs(unit_normal_vectors_length - 1)<1E-10)==true);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: 3D polytope (triangular base pyramid with cut-out on face 1 and 2)
%                  4
%                 / \ >
%                /   \  >
%               / (3) \   >
%              /    1  \ 2 < > 3
%             /      <  \   /
%            /   <  (4)  \ /
%           1-<-----------2
%
%
% Correct answer should be:
% 1     2     3     4

figNum = 20017;
titleString = sprintf('TEST case: 3D polytope (triangular base pyramid with cut-out on face 1 and 2)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear vertices
vertices{1} = flipud([0 0 0; 1 2 0; 2 0 0; 1 1 0])*5;    % Bottom XY face with cut-out
vertices{2} = flipud([0 0 0; 1 1 0; 1 0.5 2])*5;  % front face left cut out
vertices{3} = flipud([1 1 0; 2 0 0; 1 0.5 2])*5;  % front face right cut out
vertices{4} = flipud([2 0 0; 1 2 0; 1 0.5 2])*5;  % right face
vertices{5} = flipud([1 2 0; 0 0 0; 1 0.5 2])*5;  % left face


polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, -1);
Nvertices = length(polytopeStructure.polyPatch.Vertices(:,1));

% Call the function
[unit_normal_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
Nfaces    = length(vertices);
assert(length(unit_normal_vectors(:,1)) == Nfaces);

assert(length(vector_direction_of_unit_cut(:,1)) == Nvertices);
assert(length(flag_vertexIsNonConvex(:,1)) == Nvertices);

% Check that all unit vectors are unit length
unit_normal_vectors_length = sum(unit_normal_vectors.^2,2).^0.5;
assert(all(abs(unit_normal_vectors_length - 1)<1E-10)==true);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: 3D polytope (square bottom pyramid cut into cube)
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
% Unfinished (commented out 2025_10_02): kept here, still commented out.

% URHERE
% figNum = 20018;
% titleString = sprintf('TEST case: 3D polytope (square bottom pyramid cut into cube)');
% fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
% figHandle = figure(figNum); clf(figHandle);
%
% clear vertices
% % vertices{1} = flipud([0 0 0; 0 2 0; 2 2 0; 2 0 0])*5;  % Pyramid bottom XY face
% vertices{1} = ([0 0 0; 2 0 0; 1 1 2])*5;         % Pyramid front face
% vertices{2} = ([2 0 0; 2 2 0; 1 1 2])*5;         % Pyramid right face
% vertices{3} = ([2 2 0; 0 2 0; 1 1 2])*5;         % Pyramid back face
% vertices{4} = ([0 2 0; 0 0 0; 1 1 2])*5;         % Pyramid left face
%
% vertices{5} = flipud([0 0 0; 0 0 1; 0 1 1; 0 1 0])*10;  % Cube bottom YZ face
% vertices{6} = flipud([0 0 0; 1 0 0; 1 0 1; 0 0 1])*10;  % Cube bottom XZ face
% vertices{7} = flipud([1 1 1; 0 1 1; 0 0 1; 1 0 1])*10;  % Cube top XY face
% vertices{8} = flipud([1 1 1; 1 0 1; 1 0 0; 1 1 0])*10;  % Cube top YZ face
% vertices{9} = flipud([1 1 1; 1 1 0; 0 1 0; 0 1 1])*10;  % Cube top XZ face
%
% polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, -1);
% Nvertices = length(polytopeStructure.polyPatch.Vertices(:,1));
%
% % Call the function
% [unit_normal_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
%     fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,figNum);
%
% sgtitle(figHandle, titleString, 'Interpreter','none');
%
% % Check variable types
% Nfaces    = length(vertices);
% assert(length(unit_normal_vectors(:,1)) == Nfaces);
%
% assert(length(vector_direction_of_unit_cut(:,1)) == Nvertices);
% assert(length(flag_vertexIsNonConvex(:,1)) == Nvertices);
%
% % Check that all unit vectors are unit length
% unit_normal_vectors_length = sum(unit_normal_vectors.^2,2).^0.5;
% assert(all(abs(unit_normal_vectors_length - 1)<1E-10)==true);
%
% % Make sure plot opened up
% assert(~isempty(findobj(figHandle,'Type','axes')));

% Calling forms: the older positional form and the Name=Value form

%% TEST case: Old positional and new Name=Value calls give the same results
figNum = 20019;
titleString = sprintf('TEST case: Old positional and new Name=Value calls give the same results');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% All three kinds of first input: a closed vertex matrix, a cell array of
% them, and a polytope structure (two triangles that share vertices, so
% that some outputs are cell arrays)
clear vertices
vertices{1} = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
vertices{2} = [12 0; 15 0; 15 3; 12 0];
clear trianglesSharingVertices
trianglesSharingVertices{1} = [0 0; 1 0; 1 1];
trianglesSharingVertices{2} = [0 0; 1 1; 0 1];
firstInputs = {vertices{1}, vertices, fcn_VSkel_polytopeFillStructureFromVertices(trianglesSharingVertices, (-1))};

for ith_input = 1:length(firstInputs)
    thisInput = firstInputs{ith_input};

    % Without the optional input
    [normalsOld, projectionsOld, cutsOld, flagsOld] = fcn_VSkel_polytopeFindUnitDirectionVectors(thisInput);
    [normalsNew, projectionsNew, cutsNew, flagsNew] = fcn_VSkel_polytopeFindUnitDirectionVectors(thisInput, FigNum=[]);
    assert(isequal(normalsOld,normalsNew));
    assert(isequal(projectionsOld,projectionsNew));
    assert(isequal(cutsOld,cutsNew));
    assert(isequal(flagsOld,flagsNew));

    % Empty figure number, positional form
    [normalsOld, projectionsOld, cutsOld, flagsOld] = fcn_VSkel_polytopeFindUnitDirectionVectors(thisInput, []);
    assert(isequal(normalsOld,normalsNew));
    assert(isequal(projectionsOld,projectionsNew));
    assert(isequal(cutsOld,cutsNew));
    assert(isequal(flagsOld,flagsNew));

    % Fast mode, both forms
    [normalsOld, projectionsOld, cutsOld, flagsOld] = fcn_VSkel_polytopeFindUnitDirectionVectors(thisInput, -1);
    [normalsNew, projectionsNew, cutsNew, flagsNew] = fcn_VSkel_polytopeFindUnitDirectionVectors(thisInput, FigNum=-1);
    assert(isequal(normalsOld,normalsNew));
    assert(isequal(projectionsOld,projectionsNew));
    assert(isequal(cutsOld,cutsNew));
    assert(isequal(flagsOld,flagsNew));

    % With a figure, both forms
    [normalsOld, projectionsOld, cutsOld, flagsOld] = fcn_VSkel_polytopeFindUnitDirectionVectors(thisInput, figNum);
    [normalsNew, projectionsNew, cutsNew, flagsNew] = fcn_VSkel_polytopeFindUnitDirectionVectors(thisInput, FigNum=figNum);
    assert(isequal(normalsOld,normalsNew));
    assert(isequal(projectionsOld,projectionsNew));
    assert(isequal(cutsOld,cutsNew));
    assert(isequal(flagsOld,flagsNew));
end

sgtitle(figHandle, titleString, 'Interpreter','none');

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: An input given both ways is an error
figNum = 20020;
titleString = sprintf('TEST case: An input given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;

% The figure number given both as the positional fig_num and as FigNum
flagErrored = false;
try
    fcn_VSkel_polytopeFindUnitDirectionVectors(vertices, figNum, FigNum=figNum);
catch
    flagErrored = true;
end
assert(flagErrored);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Inputs the 2D calculation cannot use are errors
figNum = 20021;
titleString = sprintf('TEST case: Inputs the 2D calculation cannot use are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A structure whose fourth vertex is in no polygon: (5,5) has no edges
notClosed.polyPatch.Vertices = [0 0; 1 0; 0 1; 5 5];
notClosed.polyPatch.Faces = [1 2 3];
notClosed.subPolyPatch(1).Vertices = [0 0; 1 0; 0 1];
notClosed.subPolyPatch(1).Faces = [1 2; 2 3; 3 1];

% A structure with an edge of no length: vertices 2 and 3 are both (1,0),
% so that edge has no direction, and the corner at vertex 2 cannot be found
zeroLengthEdge.polyPatch.Vertices = [0 0; 1 0; 1 0; 0 1];
zeroLengthEdge.polyPatch.Faces = [1 2 3 4];
zeroLengthEdge.subPolyPatch(1).Vertices = [0 0; 1 0; 1 0; 0 1];
zeroLengthEdge.subPolyPatch(1).Faces = [1 2; 2 3; 3 4; 4 1];

% Each bad input, and the text its error message must contain
badCases = {
    [0 0 0; 1 0 0; 0 1 0; 0 0 0], 'other than 2D';      % a 3-column vertex matrix
    notClosed,                    'not part of a closed polygon';
    zeroLengthEdge,               'Degenerate A matrix'};
for ith_case = 1:size(badCases,1)
    flagErrored = false;
    try
        fcn_VSkel_polytopeFindUnitDirectionVectors(badCases{ith_case,1}, FigNum=[]);
    catch ME
        flagErrored = true;
        assert(contains(ME.message, badCases{ith_case,2}));
    end
    assert(flagErrored);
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

vertices = [0 0; 2 0; 1 2; 0 1]*5;
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
Nvertices = length(polytopeStructure.polyPatch.Vertices(:,1));

% Call the function
[unit_normal_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure, FigNum=[]);

% Check variable types
assert(length(unit_normal_vectors(:,1)) == Nvertices);

assert(length(vector_direction_of_unit_cut(:,1)) == Nvertices);
assert(length(flag_vertexIsNonConvex(:,1)) == Nvertices);

% Check that all unit vectors are unit length
unit_normal_vectors_length = sum(unit_normal_vectors.^2,2).^0.5;
assert(all(abs(unit_normal_vectors_length - 1)<1E-10)==true);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

vertices = [0 0; 2 0; 1 2; 0 1]*5;
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
Nvertices = length(polytopeStructure.polyPatch.Vertices(:,1));

% Call the function
[unit_normal_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure, FigNum=-1);

% Check variable types
assert(length(unit_normal_vectors(:,1)) == Nvertices);

assert(length(vector_direction_of_unit_cut(:,1)) == Nvertices);
assert(length(flag_vertexIsNonConvex(:,1)) == Nvertices);

% Check that all unit vectors are unit length
unit_normal_vectors_length = sum(unit_normal_vectors.^2,2).^0.5;
assert(all(abs(unit_normal_vectors_length - 1)<1E-10)==true);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 100;

vertices = [0 0; 2 0; 1 2; 0 1]*5;
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));

% Normal mode
tic;
for ith_test = 1:Niterations
    [unit_normal_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
        fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,[]); %#ok<ASGLU>
end
slow_method = toc;

% Fast mode, figNum=-1
tic;
for ith_test = 1:Niterations
    [unit_normal_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
        fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,-1); %#ok<ASGLU>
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
% Cases that once failed, kept so the bug cannot come back unseen.

% close all;

%% BUG case 90001: 2D form, a closed vertex matrix (VertexSkeleton B001)
% The 2D vertex skeleton functions pass a closed vertex matrix (first row
% repeated at the end) and need one output row per matrix row. In 2025
% the function was changed to take only a polytope structure, which
% broke them (B001, 2026-12-11). Unit square, counter-clockwise.
figNum = 90001;
titleString = sprintf('BUG case: 2D form, a closed vertex matrix (VertexSkeleton B001)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vertices = [0 0; 1 0; 1 1; 0 1; 0 0];
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);

% One row per row of the vertex matrix
assert(isequal(size(unit_normal_vectors),[5 2]));
assert(isequal(size(unit_vertex_projection_vectors),[5 2]));
assert(isequal(size(vector_direction_of_unit_cut),[5 2]));
assert(isequal(size(flag_vertexIsNonConvex),[5 1]));

% Known values: the bottom edge's inward normal points up; the corner at
% the origin moves along [1 1] for a unit cut; no vertex is non-convex
assert(max(abs(unit_normal_vectors(1,:) - [0 1]))<1E-10);
assert(max(abs(vector_direction_of_unit_cut(1,:) - [1 1]))<1E-10);
assert(~any(flag_vertexIsNonConvex));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% BUG case 90002: 2D form with a figure (VertexSkeleton B001)
figNum = 90002;
titleString = sprintf('BUG case: 2D form with a figure (VertexSkeleton B001)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 1 0; 1 1; 0 1; 0 0];
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,figNum); %#ok<ASGLU>

sgtitle(figHandle, titleString, 'Interpreter','none');

% Make sure the plot was drawn in this figure (found by its number, not
% by gcf, which can move in hidden runs)
fh = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(fh));
assert(~isempty(findall(fh,'Type','quiver')));

%% BUG case 90003: a cell array of vertex matrices (VertexSkeleton B014)
% Each polytope's result must be the same as when it is given alone.
figNum = 90003;
titleString = sprintf('BUG case: a cell array of vertex matrices (VertexSkeleton B014)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear vertices
vertices{1} = [0 0; 10 0; 10 5; 0 5; 0 0];
vertices{2} = [4 1; 4 4; 6 4; 6 1; 4 1]; % clockwise: a hole
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

for ith_polytope = 1:2
    [normalsAlone, projectionsAlone, cutsAlone, flagsAlone]  = ...
        fcn_VSkel_polytopeFindUnitDirectionVectors(vertices{ith_polytope},-1);
    assert(isequal(unit_normal_vectors{ith_polytope},normalsAlone));
    assert(isequal(unit_vertex_projection_vectors{ith_polytope},projectionsAlone));
    assert(isequal(vector_direction_of_unit_cut{ith_polytope},cutsAlone));
    assert(isequal(flag_vertexIsNonConvex{ith_polytope},flagsAlone));
end

% The hole's corners move away from its middle
assert(max(abs(vector_direction_of_unit_cut{2}(1,:) - [-1 -1]))<1E-10);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% BUG case 90004: polygons that share vertices (VertexSkeleton B015)
% Two triangles share the edge from (0,0) to (1,1). Each shared vertex moves
% in a different direction for each triangle. Worked out by hand: for a unit
% cut of the lower triangle, the vertex (0,0) moves up 1 (bottom edge) and
% right 1+sqrt(2) (so that it is 1 from the diagonal).
figNum = 90004;
titleString = sprintf('BUG case: polygons that share vertices (VertexSkeleton B015)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear vertices
vertices{1} = [0 0; 1 0; 1 1];
vertices{2} = [0 0; 1 1; 0 1];
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
assert(isequal(polytopeStructure.polyPatch.Vertices,[0 0; 1 0; 1 1; 0 1]));

[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,figNum); %#ok<ASGLU>

sgtitle(figHandle, titleString, 'Interpreter','none');

assert(isequal(size(unit_normal_vectors),[6 2])); % One row per edge
assert(iscell(vector_direction_of_unit_cut));
s = 1+sqrt(2);
expectedDirections = {[s 1; 1 s]; [-1 1]; [-1 -s; -s -1]; [1 -1]};
for ith_vertex = 1:4
    assert(isequal(size(vector_direction_of_unit_cut{ith_vertex}),size(expectedDirections{ith_vertex})));
    assert(max(abs(vector_direction_of_unit_cut{ith_vertex}-expectedDirections{ith_vertex}),[],'all')<1E-10);
end
assert(~any(flag_vertexIsNonConvex));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% BUG case 90005: a vertex in the middle of a straight wall (VertexSkeleton B017)
% The two edges at (2,0) have the same normal, so the vertex moves along it
figNum = 90005;
titleString = sprintf('BUG case: a vertex in the middle of a straight wall (VertexSkeleton B017)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices([0 0; 2 0; 4 0; 4 4; 0 4], (-1));
[~, ~, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,-1);
assert(max(abs(vector_direction_of_unit_cut - [1 1; 0 1; -1 1; -1 -1; 1 -1]),[],'all')<1E-10);
assert(~any(flag_vertexIsNonConvex));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% BUG case 90006: a structure's projection vectors have length 1 (VertexSkeleton W009)
% For a structure, unit_vertex_projection_vectors were the cut vectors
% themselves (length sqrt(2) at a square's corner).
figNum = 90006;
titleString = sprintf('BUG case 90006: a structure''s projection vectors have length 1');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A square, and two triangles that share vertices (cell-array output)
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices([0 0; 2 0; 2 2; 0 2; 0 0], (-1));
[~, unit_vertex_projection_vectors, vector_direction_of_unit_cut] = fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,-1);
assert(max(abs(sum(unit_vertex_projection_vectors.^2,2) - 1))<1E-12);
assert(max(abs(unit_vertex_projection_vectors(1,:) - [1 1]/sqrt(2)))<1E-12);
assert(max(abs(vector_direction_of_unit_cut(1,:) - [1 1]))<1E-12); % the cut vectors are unchanged

clear vertices
vertices{1} = [0 0; 1 0; 1 1];
vertices{2} = [0 0; 1 1; 0 1];
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
[~, unit_vertex_projection_vectors] = fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,-1);
allProjections = vertcat(unit_vertex_projection_vectors{:});
assert(max(abs(sum(allProjections.^2,2) - 1))<1E-12);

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
%  |_|  |_|\__,_|_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
