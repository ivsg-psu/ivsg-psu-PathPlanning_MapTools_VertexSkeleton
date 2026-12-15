% script_test_fcn_VSkel_plotPolytopeDetails.m
% tests fcn_VSkel_plotPolytopeDetails.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2025_05_04 by Sean Brennan
% - first written by S. Brennan
%
% 2025_05_15 by Sean Brennan
% - added case where vertices can be only one point
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - added BUG case 90001: a closed 2D vertex matrix with every option on
%   % (VertexSkeleton B002, B003, B006)
% - added BUG case 90002: two polytopes plotted into one figure
%   % (VertexSkeleton B005)
% - cases 1 and 3 give one face vector per edge, as a 2D face is an edge
%   % (VertexSkeleton B012, D012); they gave one per polygon
% - added BUG case 90003: one face vector per edge for polygons that
%   % share vertices (VertexSkeleton B012)
%
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - added BUG case 90004: vertex vectors given as a cell array in 2D
%   % (VertexSkeleton B015)
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - moved to test script template v1.2 (VertexSkeleton W003, D019): DEMO,
%   % TEST, FAST, BUG and fail sections; 5-digit figure numbers; plots
%   % checked in the case's own figure, not gcf
%   % * The three "Demonstration Examples" (old figures 1-3) are DEMO
%   %   % 10001-10003. The two "Basic testing examples" (1001, 1002; the
%   %   % second was titled "Demonstration case 2: one point") are TEST
%   %   % 20001 and 20002. BUG cases 90001-90004 keep their numbers and
%   %   % text. The function only plots, so there are no FAST cases.
%   % * No fail conditions yet; nothing dropped

% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - added BUG case 90005: 2D arrows take their formatting, and every
%   % vertex of a structure gets a ghostline (W009)

% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the function takes Name=Value options (VertexSkeleton W006, D020): the
%   % DEMO calls use FaceVectorsToPlot=, VertexVectorsToPlot=,
%   % PlotFormatting= and FigNum=; added TEST case 20003 (the old
%   % positional and new Name=Value calls draw the same plot, and both stop
%   % without a figure number) and TEST case 20004 (an input given both
%   % ways is an error)

% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - fast mode (FigNum=-1) now plots into the current figure
%   % (VertexSkeleton W013): TEST case 20003 no longer expects -1 to be an
%   % error; new FAST cases 80001 (no figure number is an error) and 80002
%   % (fast mode draws the same plot as normal mode), BUG case 90006 (both
%   % forms of fast mode run and draw), and a fail condition

% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - 2D only (VertexSkeleton W043, D060): this script had no 3D cases, so no
%   % case was removed (whole copies of the script as it was are in
%   % Archive3D/Functions/). A 3D fail example was added to the fail
%   % conditions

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
% h_fig = fcn_VSkel_plotPolytopeDetails(vertices, ...
%     (FaceVectorsToPlot=faceVectorsToPlot), (VertexVectorsToPlot=vertexVectorsToPlot), ...
%     (PlotFormatting=plot_formatting), FigNum=figNum)

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: Two separate triangles, no merged edges
figNum = 10001;
titleString = sprintf('DEMO case: Two separate triangles, no merged edges');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear vertices
vertices{1} = [0 0; 1 0; 1 1];
vertices{2} = [2 2; 3 4; 1 5];
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
% In 2D, a "face" is an edge (D012): one vector per edge, and the edges
% are the rows of the subPolyPatch faces
Nfaces = sum(arrayfun(@(onePatch) size(onePatch.Faces,1), polytopeStructure.subPolyPatch));
randAngles = rand(Nfaces,1)*2*pi;
randomFaceVectors = [cos(randAngles) sin(randAngles)];
Nvertices = length(polytopeStructure.polyPatch.Vertices(:,1));
randAngles = rand(Nvertices,1)*2*pi;
randomVertexVectors = [cos(randAngles) sin(randAngles)];

% Turn on the vertex and face (edge) labels
clear plot_formatting
plot_formatting.vertices_plot.vertexLabels_flagOn = 1;
plot_formatting.vertices_plot.faceLabels_flagOn = 1;

% The call, exactly as you would type it:
%   polytopeStructure                       - the polytopes to plot, made above
%   FaceVectorsToPlot=randomFaceVectors     - one vector per edge, drawn at the edge's middle
%   VertexVectorsToPlot=randomVertexVectors - one vector per vertex, drawn at the vertex
%   PlotFormatting=plot_formatting          - the plot style; fields left out use defaults
%   FigNum=figNum                           - the figure to plot into
h_fig = fcn_VSkel_plotPolytopeDetails(polytopeStructure, FaceVectorsToPlot=randomFaceVectors, VertexVectorsToPlot=randomVertexVectors, PlotFormatting=plot_formatting, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(ishandle(h_fig));

% Check that it is the correct figure
assert(isequal(h_fig.Number,figNum));

% Make sure plot opened up: this case's figure has axes in it. (Do not
% check gcf: in hidden runs MATLAB can make an earlier figure current.)
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: Plotting as in fcn_VSkel_polytopeFindUnitDirectionVectors
figNum = 10002;
titleString = sprintf('DEMO case: Plotting as in fcn_VSkel_polytopeFindUnitDirectionVectors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 2 0; 1 2; 0 1]*5;
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
[unit_normal_vectors, vector_direction_of_unit_cut, ~] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,-1);

% Turn on the vertex and face (edge) labels
clear plot_formatting
plot_formatting.vertices_plot.vertexLabels_flagOn = 1;
plot_formatting.vertices_plot.faceLabels_flagOn = 1;

% The call, exactly as you would type it:
%   polytopeStructure                                - the polytope to plot, made above
%   FaceVectorsToPlot=unit_normal_vectors            - the inward normal of each edge
%   VertexVectorsToPlot=vector_direction_of_unit_cut - how each vertex moves for a cut of 1
%   PlotFormatting=plot_formatting                   - the plot style; fields left out use defaults
%   FigNum=figNum                                    - the figure to plot into
h_fig = fcn_VSkel_plotPolytopeDetails(polytopeStructure, FaceVectorsToPlot=unit_normal_vectors, VertexVectorsToPlot=vector_direction_of_unit_cut, PlotFormatting=plot_formatting, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(ishandle(h_fig));

% Check that it is the correct figure
assert(isequal(h_fig.Number,figNum));

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: Two triangles with a merged edge in 2D
figNum = 10003;
titleString = sprintf('DEMO case: Two triangles with a merged edge in 2D');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear vertices
vertices{1} = [0 0; 1 0; 1 1];
vertices{2} = [0 0; 1 1; 0 1];
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
% In 2D, a "face" is an edge (D012): one vector per edge, and the edges
% are the rows of the subPolyPatch faces
Nfaces = sum(arrayfun(@(onePatch) size(onePatch.Faces,1), polytopeStructure.subPolyPatch));
randAngles = rand(Nfaces,1)*2*pi;
randomFaceVectors = [cos(randAngles) sin(randAngles)];
Nvertices = length(polytopeStructure.polyPatch.Vertices(:,1));
randAngles = rand(Nvertices,1)*2*pi;
randomVertexVectors = [cos(randAngles) sin(randAngles)];

% Turn on the vertex and face (edge) labels
clear plot_formatting
plot_formatting.vertices_plot.vertexLabels_flagOn = 1;
plot_formatting.vertices_plot.faceLabels_flagOn = 1;

% The call, exactly as you would type it:
%   polytopeStructure                       - the polytopes to plot, made above
%   FaceVectorsToPlot=randomFaceVectors     - one vector per edge, drawn at the edge's middle
%   VertexVectorsToPlot=randomVertexVectors - one vector per vertex, drawn at the vertex
%   PlotFormatting=plot_formatting          - the plot style; fields left out use defaults
%   FigNum=figNum                           - the figure to plot into
h_fig = fcn_VSkel_plotPolytopeDetails(polytopeStructure, FaceVectorsToPlot=randomFaceVectors, VertexVectorsToPlot=randomVertexVectors, PlotFormatting=plot_formatting, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(ishandle(h_fig));

% Check that it is the correct figure
assert(isequal(h_fig.Number,figNum));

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

%% TEST case: Setting plot styles
figNum = 20001;
titleString = sprintf('TEST case: Setting plot styles');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 2 0; 1 2; 0 1]*5;
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
[unit_normal_vectors, vector_direction_of_unit_cut, ~] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,-1);
clear plot_formatting
plot_formatting.vertices_plot.vertexLabels_flagOn = 1;
plot_formatting.vertices_plot.faceLabels_flagOn = 1;

plot_formatting.vertices_plot.faceLabels_Color = [0 0 0]; % Change text to black

h_fig =  fcn_VSkel_plotPolytopeDetails(...
       polytopeStructure,...
       (unit_normal_vectors), ...  % unit_normal_vectors
       (vector_direction_of_unit_cut), ... % vector_direction_of_unit_cut
       (plot_formatting),... % plot_formatting
       (figNum));  % fig_num

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(ishandle(h_fig));

% Check that it is the correct figure
assert(isequal(h_fig.Number,figNum));

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: One point
figNum = 20002;
titleString = sprintf('TEST case: One point');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 2; 0 2]; % A single point
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
[unit_normal_vectors, vector_direction_of_unit_cut, ~] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,-1);
clear plot_formatting
plot_formatting.vertices_plot.vertexLabels_flagOn = 1;
plot_formatting.vertices_plot.faceLabels_flagOn = 1;

plot_formatting.vertices_plot.faceLabels_Color = [0 0 0]; % Change text to black

h_fig =  fcn_VSkel_plotPolytopeDetails(...
       polytopeStructure,...
       (unit_normal_vectors), ...  % unit_normal_vectors
       (vector_direction_of_unit_cut), ... % vector_direction_of_unit_cut
       (plot_formatting),... % plot_formatting
       (figNum));  % fig_num

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(ishandle(h_fig));

% Check that it is the correct figure
assert(isequal(h_fig.Number,figNum));

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Old positional and new Name=Value calls give the same results
% Each pair of calls draws into the same figure (cleared in between), so
% the figure handles they give back, and everything drawn, must be equal.
% Without a figure number the function has no figure to plot into, so
% every form stops with an error. (Fast mode, -1, plots into the current
% figure: FAST case 80002.)
figNum = 20003;
titleString = sprintf('TEST case: Old positional and new Name=Value calls give the same results');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 2 0; 1 2; 0 1]*5;
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
[unit_normal_vectors, ~, vector_direction_of_unit_cut] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,-1);
plot_formatting = struct;
plot_formatting.vertices_plot.vertexLabels_flagOn = 1;
plot_formatting.vertices_plot.faceLabels_flagOn = 1;
plot_formatting.vertexProjectionGhostLines_flagOn = 1;

% With every optional input
h_figOld = fcn_VSkel_plotPolytopeDetails(polytopeStructure, unit_normal_vectors, vector_direction_of_unit_cut, plot_formatting, figNum);
plottedOld = fcn_INTERNAL_plottedData(h_figOld);
clf(figHandle);
h_figNew = fcn_VSkel_plotPolytopeDetails(polytopeStructure, FaceVectorsToPlot=unit_normal_vectors, VertexVectorsToPlot=vector_direction_of_unit_cut, PlotFormatting=plot_formatting, FigNum=figNum);
plottedNew = fcn_INTERNAL_plottedData(h_figNew);
assert(isequal(h_figOld, h_figNew));
assert(isequal(plottedOld, plottedNew));
assert(numel(plottedNew)>4);

% With only the figure number, for a vertex matrix
closedVertices = [vertices; vertices(1,:)];
clf(figHandle);
h_figOld = fcn_VSkel_plotPolytopeDetails(closedVertices, [], [], [], figNum);
plottedOld = fcn_INTERNAL_plottedData(h_figOld);
clf(figHandle);
h_figNew = fcn_VSkel_plotPolytopeDetails(closedVertices, FigNum=figNum);
plottedNew = fcn_INTERNAL_plottedData(h_figNew);
assert(isequal(h_figOld, h_figNew));
assert(isequal(plottedOld, plottedNew));
assert(~isempty(plottedNew));

% Without a figure number: every form stops with an error
callsWithoutFigure = {
    @() fcn_VSkel_plotPolytopeDetails(closedVertices)
    @() fcn_VSkel_plotPolytopeDetails(closedVertices, [], [], [], [])
    @() fcn_VSkel_plotPolytopeDetails(closedVertices, FigNum=[])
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
% Each optional input given positionally AND as a Name=Value option
figNum = 20004;
titleString = sprintf('TEST case: An input given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

closedVertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
[unit_normal_vectors, ~, vector_direction_of_unit_cut] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(closedVertices,-1);
plot_formatting = struct;
plot_formatting.vertices_plot.vertexLabels_flagOn = 1;

callsGivenTwice = {
    @() fcn_VSkel_plotPolytopeDetails(closedVertices, unit_normal_vectors, [], [], figNum, FaceVectorsToPlot=unit_normal_vectors)
    @() fcn_VSkel_plotPolytopeDetails(closedVertices, [], vector_direction_of_unit_cut, [], figNum, VertexVectorsToPlot=vector_direction_of_unit_cut)
    @() fcn_VSkel_plotPolytopeDetails(closedVertices, [], [], plot_formatting, figNum, PlotFormatting=plot_formatting)
    @() fcn_VSkel_plotPolytopeDetails(closedVertices, [], [], [], figNum, FigNum=figNum)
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

closedVertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;

% With no figure number there is nothing to plot into: an error, and no
% figure is opened
oldFigHandles = get(groot, 'Children');
flag_errored = false;
try
    fcn_VSkel_plotPolytopeDetails(closedVertices, FigNum=[]);
catch ME
    flag_errored = contains(ME.message,'needs a figure number');
end
assert(flag_errored);
assert(isequal(get(groot, 'Children'), oldFigHandles));

%% Basic fast mode - FAST MODE plots into the current figure
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figHandle = figure(figNum); clf(figHandle);

closedVertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
[unit_normal_vectors, ~, vector_direction_of_unit_cut] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(closedVertices,-1);
plot_formatting = struct;
plot_formatting.vertices_plot.vertexLabels_flagOn = 1;
plot_formatting.vertexProjectionGhostLines_flagOn = 1;

% Normal mode, into this figure, to compare with
h_figNormal = fcn_VSkel_plotPolytopeDetails(closedVertices, FaceVectorsToPlot=unit_normal_vectors, VertexVectorsToPlot=vector_direction_of_unit_cut, PlotFormatting=plot_formatting, FigNum=figNum);
plottedNormal = fcn_INTERNAL_plottedData(h_figNormal);

% Fast mode, into the current figure (made current by its handle, which
% does not bring it forward)
clf(figHandle);
set(groot,'CurrentFigure',figHandle);
h_figFast = fcn_VSkel_plotPolytopeDetails(closedVertices, FaceVectorsToPlot=unit_normal_vectors, VertexVectorsToPlot=vector_direction_of_unit_cut, PlotFormatting=plot_formatting, FigNum=-1);
plottedFast = fcn_INTERNAL_plottedData(h_figFast);

% The same figure, with the same plot
assert(isequal(h_figFast, figHandle));
assert(isequal(plottedFast, plottedNormal));
assert(numel(plottedFast)>4);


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

%% BUG case 90001: a closed 2D vertex matrix, all options on (VertexSkeleton B002, B003)
% The 2D vertex skeleton functions plot a closed vertex matrix (first row
% repeated at the end), not a polytope structure. In 2025 this path broke
% (B002), and the non-convex markers read the wrong output (B003).
% Non-convex polytope: vertex 4, at (1,1), points inward.
figNum = 90001;
titleString = sprintf('BUG case 90001: a closed 2D vertex matrix, all options on (VertexSkeleton B002, B003)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 2 0; 2 2; 1 1; 0 2; 0 0];
[unit_normal_vectors, ~, vector_direction_of_unit_cut] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);

plot_formatting = struct;
plot_formatting.edgeGhostLines_flagOn = 1;
plot_formatting.vertexProjectionGhostLines_flagOn = 1;
plot_formatting.vertexIsNonConvex_flagOn = 1;
plot_formatting.vertices_plot.vertexLabels_flagOn = 1;
plot_formatting.vertices_plot.faceLabels_flagOn = 1;

h_fig =  fcn_VSkel_plotPolytopeDetails(...
       vertices,...
       (unit_normal_vectors), ...  % faceVectorsToPlot
       (vector_direction_of_unit_cut), ... % vertexVectorsToPlot
       (plot_formatting),... % plot_formatting
       (figNum));  % fig_num

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check the figure by its handle (gcf can move in hidden runs)
assert(isequal(h_fig.Number,figNum));
assert(numel(findall(h_fig,'Type','quiver'))>=2);

% The non-convex vertex is marked: some line has exactly the point (1,1)
lineHandles = findall(h_fig,'Type','line');
flag_markedNonConvex = false;
for ith_line = 1:numel(lineHandles)
    if isequal(lineHandles(ith_line).XData,1) && isequal(lineHandles(ith_line).YData,1)
        flag_markedNonConvex = true;
    end
end
assert(flag_markedNonConvex);

%% BUG case 90002: plotting a second polytope into the same figure (VertexSkeleton B005)
% The 2D functions draw several polytopes into one figure. The second
% call used to error, asking the existing axes for TileArrangement.
figNum = 90002;
titleString = sprintf('BUG case 90002: plotting a second polytope into the same figure (VertexSkeleton B005)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices1 = [0 0; 1 0; 1 1; 0 1; 0 0];
vertices2 = vertices1 + 2;
fcn_VSkel_plotPolytopeDetails(vertices1, [], [], [], figNum);
h_fig = fcn_VSkel_plotPolytopeDetails(vertices2, [], [], [], figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Both polytopes are drawn in the one figure
assert(isequal(h_fig.Number,figNum));
lineHandles = findall(h_fig,'Type','line');
assert(numel(lineHandles)>=2);

%% BUG case 90003: one face vector per edge for 2D polygons that share vertices (VertexSkeleton B012)
% In 2D, a "face" is an edge (D012). Two triangles that share an edge have
% 6 edges but only 4 vertices; the function used to size the edge
% midpoints by the vertex count, so quiver failed with a size mismatch.
figNum = 90003;
titleString = sprintf('BUG case 90003: one face vector per edge for 2D polygons that share vertices (VertexSkeleton B012)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear vertices
vertices{1} = [0 0; 1 0; 1 1];
vertices{2} = [0 0; 1 1; 0 1];
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));

% One vector per edge: the edges are the rows of the subPolyPatch faces
Nedges = sum(arrayfun(@(onePatch) size(onePatch.Faces,1), polytopeStructure.subPolyPatch));
assert(Nedges==6);
edgeVectors = repmat([0 1], Nedges, 1);

h_fig = fcn_VSkel_plotPolytopeDetails(polytopeStructure, edgeVectors, [], [], figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% One arrow per edge, drawn in this figure
assert(isequal(h_fig.Number,figNum));
quiverHandles = findall(h_fig,'Type','quiver');
assert(isscalar(quiverHandles));
assert(numel(quiverHandles.XData)==Nedges);

%% BUG case 90004: vertex vectors as a cell array, in 2D (VertexSkeleton B015)
% Where polygons share a vertex, it has one vector per polygon, so the
% vectors come as a cell array. The two triangles have 4 vertices, 2 of them
% shared, so there are 6 vectors.
figNum = 90004;
titleString = sprintf('BUG case 90004: vertex vectors as a cell array, in 2D (VertexSkeleton B015)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear vertices
vertices{1} = [0 0; 1 0; 1 1];
vertices{2} = [0 0; 1 1; 0 1];
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
[~, ~, vector_direction_of_unit_cut] = fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,-1);
assert(iscell(vector_direction_of_unit_cut));

plot_formatting = struct;
plot_formatting.vertexProjectionGhostLines_flagOn = 1;
h_fig = fcn_VSkel_plotPolytopeDetails(polytopeStructure, [], vector_direction_of_unit_cut, plot_formatting, figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

assert(isequal(h_fig.Number,figNum));
quiverHandles = findall(h_fig,'Type','quiver');
assert(isscalar(quiverHandles));
assert(numel(quiverHandles.XData)==6);

%% BUG case 90005: 2D arrows take their formatting; every vertex of a structure gets a ghostline (VertexSkeleton W009)
% The 2D arrows ignored their color and width, and a structure's last
% vertex had no ghostline.
figNum = 90005;
titleString = sprintf('BUG case 90005: 2D arrow formatting, and a ghostline for every vertex');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices([0 0; 2 0; 2 2; 0 2; 0 0], (-1));
[unit_normal_vectors, ~, vector_direction_of_unit_cut] = fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,-1);

plot_formatting = struct;
plot_formatting.vertexProjectionGhostLines_flagOn = 1;
plot_formatting.vertexProjectionGhostLines_plot.Color = [0.1 0.2 0.3]; % a color no other line uses
plot_formatting.faceVectorsToPlot_plot.Color = [1 0 0];
plot_formatting.faceVectorsToPlot_plot.LineWidth = 4;
h_fig = fcn_VSkel_plotPolytopeDetails(polytopeStructure, unit_normal_vectors, vector_direction_of_unit_cut, plot_formatting, figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% The face arrows are red and 4 wide
quiverHandles = findall(h_fig,'Type','quiver');
isFaceArrow = arrayfun(@(oneQuiver) isequal(oneQuiver.Color,[1 0 0]), quiverHandles);
assert(nnz(isFaceArrow)==1);
assert(quiverHandles(isFaceArrow).LineWidth==4);

% One ghostline per vertex: 4 for the square
lineHandles = findall(h_fig,'Type','line');
isGhostLine = arrayfun(@(oneLine) isequal(oneLine.Color,[0.1 0.2 0.3]), lineHandles);
assert(nnz(isGhostLine)==4);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% BUG case 90006: fast mode stopped with an error (VertexSkeleton W013)
% Before 2026_12_13, FigNum=-1 (and the old positional -1) stopped with
% "needs a figure number". Now fast mode plots into the current figure.
figNum = 90006;
titleString = sprintf('BUG case 90006: fast mode stopped with an error (VertexSkeleton W013)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

closedVertices = [0 0; 1 0; 1 1; 0 1; 0 0];

% Both forms of fast mode run, and draw the square into the current figure
set(groot,'CurrentFigure',figHandle);
h_figOld = fcn_VSkel_plotPolytopeDetails(closedVertices, [], [], [], -1);
assert(isequal(h_figOld, figHandle));
assert(~isempty(findall(figHandle,'Type','line')));

clf(figHandle);
set(groot,'CurrentFigure',figHandle);
h_figNew = fcn_VSkel_plotPolytopeDetails(closedVertices, FigNum=-1);
assert(isequal(h_figNew, figHandle));
assert(~isempty(findall(figHandle,'Type','line')));

sgtitle(figHandle, titleString, 'Interpreter','none');

%% Fail conditions
if 1==0

    %% Fails because there is no figure number: the function only plots
    fcn_VSkel_plotPolytopeDetails([0 0; 1 0; 1 1; 0 1; 0 0]);

    %% Fails because 3D input is set aside in Archive3D/ (stops in the input check)
    fcn_VSkel_plotPolytopeDetails([0 0 0; 1 0 0; 1 1 0; 0 0 0], FigNum=1);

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
% every line and patch, the start and length of every arrow, and every
% text label with its place. Two figures with equal lists show the same
% plot.
plotted = {};
drawnObjects = flipud(findall(figHandle,'Type','line','-or','Type','quiver','-or','Type','text','-or','Type','patch'));
for ith_object = 1:numel(drawnObjects)
    thisObject = drawnObjects(ith_object);
    switch thisObject.Type
        case 'line'
            plotted{end+1} = {'line', thisObject.XData, thisObject.YData, thisObject.Color}; %#ok<AGROW>
        case 'quiver'
            plotted{end+1} = {'quiver', thisObject.XData, thisObject.YData, thisObject.UData, thisObject.VData, thisObject.Color}; %#ok<AGROW>
        case 'text'
            plotted{end+1} = {'text', thisObject.String, thisObject.Position}; %#ok<AGROW>
        case 'patch'
            plotted{end+1} = {'patch', thisObject.Vertices, thisObject.Faces}; %#ok<AGROW>
    end
end
end % Ends fcn_INTERNAL_plottedData
