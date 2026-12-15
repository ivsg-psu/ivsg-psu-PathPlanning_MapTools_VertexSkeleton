% script_demo_VSkel_labels.m
% Demo: labels on a shrinking shape. How to tell a reader which corner is
% which (V_1, V_2, ...), which wall is which (E_1, E_2, ...), and how far
% the shape has been cut, as it shrinks; and what a negative cut (growing
% the shape outward) looks like. All labels are drawn by
% fcn_VSkel_plotLabels, into axes that already show the shape.
%
% How to run: first run script_demo_VSkel from the repo root (it puts
% this repo's folders on the path), then either choose this demo from its
% menu, or type:
%       script_demo_VSkel_labels
% To open it at a given panel (the explanation file names panels), set
% demoStartPanel first, for example:
%       demoStartPanel = 5; script_demo_VSkel_labels
%
% It shows its work in one figure of panels, with buttons along the bottom
% to go back and forward, and to play slower or faster
% (fcn_VSkel_demoPanels). It prints nothing to the Command Window. It
% plays by itself, then waits until the figure is closed. Colours: the
% original shape's area light gray, the shape at the present cut pale
% blue with dark blue edges, the skeleton thin orange, corner labels
% orange, wall labels black.
% Explanation: Documents/Documentation_VSkel_DemoExplanation_labels.md
%
% This script was written on 2026_12_15 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v1.0 (2026-12-06)

% REVISION HISTORY:
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write: menu demo 9, labels, the cut and expansion line, growing outward (VertexSkeleton W034, Q104 A)

% TO-DO:
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerPanel = 3;          % how long a still panel shows while playing
secondsPerStep = 0.6;         % how long each step of a shrinking panel shows
originalGray = 0.93*[1 1 1];  % the original shape's area

%% Check that this repo is set up
if ~exist('fcn_VSkel_demoPanels','file')
	error('Run script_demo_VSkel first, from the repo root: it puts this repo''s folders on the path.');
end

%% The goal, and where to start
if exist('demoMenuChoice','var')
	demoLabel = sprintf('Demo %s', demoMenuChoice);
	clear demoMenuChoice
else
	demoLabel = 'Demo';
end
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end
goalText = sprintf('%s: labels: which corner is which, the cut and expansion line, growing outward', demoLabel);

%% The three shapes and their skeletons
% Each skeleton is found once; every panel below draws from it.
shapeNames = {'two rooms', 'random convex', 'U'};
shapeData = struct('Loops', {}, 'Cuts', {}, 'Skeleton', {});
for ith_shape = 1:numel(shapeNames)
	thisShape = struct();
	if strcmp(shapeNames{ith_shape}, 'random convex')
		thisShape.Loops = fcn_VSkel_loadTestShape('random convex', Seed=3);
	else
		thisShape.Loops = fcn_VSkel_loadTestShape(shapeNames{ith_shape});
	end
	if ~iscell(thisShape.Loops)
		thisShape.Loops = {thisShape.Loops};
	end
	[thisShape.Cuts, thisShape.Skeleton] = fcn_VSkel_polytopeFindVertexSkeleton(thisShape.Loops, FigNum=-1);
	shapeData(ith_shape) = thisShape;
end
twoRooms = shapeData(1);
randomConvex = shapeData(2);
shapeU = shapeData(3);

% The U's first outward event: below it, growing by the skeleton's paths
% is no longer exact (the arms of the U would cross)
firstOutwardCut = fcn_VSkel_polytopeFirstOutwardCut(shapeU.Skeleton, FigNum=-1);
if ~isfinite(firstOutwardCut)
	firstOutwardCut = -0.5; % not expected for the U; a safe start
end

% The cuts of each shrinking panel
cutsHeld = linspace(0, twoRooms.Cuts(end), 12);
cutsConvex = linspace(0, randomConvex.Cuts(end), 12);
cutsSplit = linspace(0, twoRooms.Cuts(end), 12);
cutsOutward = linspace(firstOutwardCut, 0.3, 10);

%% The panels
panels = struct('Lines', {}, 'Nsteps', {}, 'Seconds', {}, 'DrawFcn', {});
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 1: two kinds of label. Corners are V_1, V_2, ... (orange, outside the shape); walls are E_1, E_2, ... (black)';
	'Their numbers follow the shape''s list of corners after its clean-up (repeated corners removed)'}, ...
	1, secondsPerPanel+1, @(demoAxes, stepIndex) fcn_INTERNAL_drawStep(demoAxes, twoRooms, 0, originalGray, ...
	{'VertexLabels', true, 'EdgeLabels', true}));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 2: labels held on the original shape (LabelTracking=''original''); the shape shrinks inside them';
	sprintf('The line below: c is the cut, e = %.2f m (the last event) - c, the expansion. Its width never changes', twoRooms.Cuts(end))}, ...
	numel(cutsHeld), secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawStep(demoAxes, twoRooms, cutsHeld(stepIndex), originalGray, ...
	{'VertexLabels', true, 'EdgeLabels', true, 'LabelTracking', 'original', 'CutLabel', 'both', 'CutLabelRange', cutsHeld([1 end])}));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 3: labels riding on the shape (LabelTracking=''inherit''): they move with their corners and walls';
	'When two corners merge, the one left keeps the smaller number; a wall that vanishes takes its label with it'}, ...
	numel(cutsConvex), secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawStep(demoAxes, randomConvex, cutsConvex(stepIndex), originalGray, ...
	{'VertexLabels', true, 'EdgeLabels', true, 'LabelTracking', 'inherit', 'CutLabel', 'both', 'CutLabelRange', cutsConvex([1 end])}));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 4: a split. At 0.5 m the neck closes, and both new corners keep the number of the corner that split';
	'Each room then shrinks to its own point; with LabelShrink=true its labels get smaller with it (never below 7 points)'}, ...
	numel(cutsSplit), secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawStep(demoAxes, twoRooms, cutsSplit(stepIndex), originalGray, ...
	{'VertexLabels', true, 'EdgeLabels', true, 'LabelTracking', 'inherit', 'LabelShrink', true, 'CutLabel', 'both', 'CutLabelRange', cutsSplit([1 end])}));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Panel 5: growing outward. A negative cut grows the shape: its corners run backward along their paths. From c = %.2f m to +0.3 m', firstOutwardCut);
	sprintf('Below %.2f m, the U''s first outward event (fcn_VSkel_polytopeFirstOutwardCut), the gap closes and the grown outline would cross itself, so the demo stops there', firstOutwardCut)}, ...
	numel(cutsOutward), secondsPerStep+0.2, @(demoAxes, stepIndex) fcn_INTERNAL_drawStep(demoAxes, shapeU, cutsOutward(stepIndex), originalGray, ...
	{'VertexLabels', true, 'LabelTracking', 'original', 'CutLabel', 'both', 'CutLabelRange', cutsOutward([1 end])}));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Summary: the label options of fcn_VSkel_plotLabels, with the call that makes each panel''s picture, for copying';
	'Draw the shape first, then call fcn_VSkel_plotLabels on the same axes (Axes=...)'}, ...
	1, secondsPerPanel+3, @(demoAxes, stepIndex) fcn_INTERNAL_drawSummary(demoAxes));

%% Show the panels
fcn_VSkel_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VSkel_labels', StartPanel=startPanel);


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

%% fcn_INTERNAL_panel
function onePanel = fcn_INTERNAL_panel(lines, Nsteps, seconds, drawFcn)
% One panel, in the form fcn_VSkel_demoPanels takes
onePanel.Lines = lines;
onePanel.Nsteps = Nsteps;
onePanel.Seconds = seconds;
onePanel.DrawFcn = drawFcn;
end % Ends fcn_INTERNAL_panel

%% fcn_INTERNAL_drawStep
function stepLines = fcn_INTERNAL_drawStep(demoAxes, thisShape, thisCut, originalGray, labelOptions)
% One step: the original area light gray, its walls black, the skeleton
% thin orange, the shape at this cut pale blue, then the labels.
% labelOptions is a cell array of Name, Value pairs for fcn_VSkel_plotLabels.
fcn_INTERNAL_fillLoops(demoAxes, thisShape.Loops, originalGray, 'Original shape');
for ith_loop = 1:numel(thisShape.Loops)
	plot(demoAxes, thisShape.Loops{ith_loop}(:,1), thisShape.Loops{ith_loop}(:,2), '-', 'Color', [0 0 0], 'LineWidth', 1, 'HandleVisibility', 'off');
end
skeletonHandles = fcn_INTERNAL_drawSkeleton(demoAxes, thisShape.Cuts, thisShape.Skeleton, max(thisCut, 0), [0.9 0.4 0.1]);
if ~isempty(skeletonHandles)
	set(skeletonHandles(1), 'HandleVisibility', 'on', 'DisplayName', 'Skeleton so far');
end
fcn_INTERNAL_drawShapeAtCut(demoAxes, thisShape.Cuts, thisShape.Skeleton, thisCut);
plot(demoAxes, NaN, NaN, 's', 'MarkerSize', 10, 'MarkerFaceColor', [0.88 0.93 0.99], 'MarkerEdgeColor', [0.03 0.19 0.42], ...
	'DisplayName', 'Shape at this cut'); % a legend entry for the pale-blue pieces
fcn_INTERNAL_setLimits(demoAxes, thisShape.Loops, thisCut);
fcn_VSkel_plotLabels(thisShape.Cuts, thisShape.Skeleton, thisCut, labelOptions{:}, Axes=demoAxes, FigNum=-1);
legend(demoAxes, 'Location', 'eastoutside');
stepLines = {sprintf('Now at a cut of %.2f m', thisCut)};
end % Ends fcn_INTERNAL_drawStep

%% fcn_INTERNAL_drawSummary
function stepLines = fcn_INTERNAL_drawSummary(demoAxes)
% The options, and the one-line call that makes each panel, as text
% (Lines kept to about 68 characters, so they fit the axes' width)
summaryText = {
	'\bfThe options of fcn\_VSkel\_plotLabels\rm';
	'VertexLabels    true: corner labels V_1, V_2, ...';
	'EdgeLabels      true: wall labels E_1, E_2, ...';
	'LabelTracking   ''original'': labels stay on the original shape';
	'                ''inherit'': labels ride on the shrinking shape';
	'LabelShrink     true: with ''inherit'', labels shrink with a piece';
	'CutLabel        ''none'', ''cut'', ''expansion'' or ''both'': c and e';
	'CutLabelFormat  ''plain'' (c, e) or ''worded'' (cut, expansion)';
	'CutLabelRange   [first last]: the c and e line keeps one width';
	'';
	'\bfEach panel\rm: draw the shape in axes ax at cut c, then';
	'1  plotLabels(cuts, skel, c, VertexLabels=true, EdgeLabels=true, Axes=ax)';
	'2  ... LabelTracking=''original'', CutLabel=''both''';
	'3  ... LabelTracking=''inherit'', CutLabel=''both''';
	'4  ... LabelTracking=''inherit'', LabelShrink=true';
	'5  ... with c below 0, down to the first outward cut'};
text(demoAxes, 0, 0.5, summaryText, 'Units', 'normalized', 'FontName', 'FixedWidth', 'FontSize', 8, ...
	'VerticalAlignment', 'middle', 'Interpreter', 'tex');
axis(demoAxes, 'off');
stepLines = {};
end % Ends fcn_INTERNAL_drawSummary

%% fcn_INTERNAL_setLimits
function fcn_INTERNAL_setLimits(demoAxes, shapeLoops, thisCut)
% Equal axes, a grid, and a margin around the shape (more when it grows
% outward, so the grown shape and its labels fit)
allPoints = vertcat(shapeLoops{:});
margin = 1.5 + max(-thisCut, 0);
axis(demoAxes, 'equal');
axis(demoAxes, [min(allPoints(:,1))-margin max(allPoints(:,1))+margin min(allPoints(:,2))-margin max(allPoints(:,2))+margin]);
grid(demoAxes, 'on');
% No x-axis label: the c and e line sits below the axes, where it would
% cover it; the y-axis label names both
ylabel(demoAxes, 'x, y (m)');
end % Ends fcn_INTERNAL_setLimits

%% fcn_INTERNAL_drawSkeleton
function lineHandles = fcn_INTERNAL_drawSkeleton(demoAxes, cut_distance, vertexSkeleton, upToCut, pathColor)
% Draws the path of every corner from the start up to the cut upToCut, in
% pathColor, as one line with NaN gaps. Thin (1.5 points), and out of the
% legend until the caller names it.
pathStarts = zeros(0,2);
pathEnds = zeros(0,2);
for ith_depth = 1:numel(cut_distance)-1
	if cut_distance(ith_depth) >= upToCut
		break
	end
	stepThisDepth = min(upToCut, cut_distance(ith_depth+1)) - cut_distance(ith_depth);
	for ith_piece = 1:numel(vertexSkeleton(ith_depth).polytope)
		thisPiece = vertexSkeleton(ith_depth).polytope(ith_piece);
		pathStarts = [pathStarts; thisPiece.Vertices]; %#ok<AGROW>
		pathEnds = [pathEnds; thisPiece.Vertices + thisPiece.vector_direction_of_unit_cut*stepThisDepth]; %#ok<AGROW>
	end
end
lineHandles = gobjects(1,0);
if isempty(pathStarts)
	return
end
xValues = [pathStarts(:,1) pathEnds(:,1) nan(size(pathStarts,1),1)]';
yValues = [pathStarts(:,2) pathEnds(:,2) nan(size(pathStarts,1),1)]';
lineHandles = plot(demoAxes, xValues(:), yValues(:), '-', 'Color', pathColor, 'LineWidth', 1.5, 'HandleVisibility', 'off');
end % Ends fcn_INTERNAL_drawSkeleton

%% fcn_INTERNAL_drawShapeAtCut
function fcn_INTERNAL_drawShapeAtCut(demoAxes, cut_distance, vertexSkeleton, thisCut)
% Draws every piece of the shape at the cut thisCut: pieces with area
% filled pale blue with dark blue edges (2 points); a line segment (two
% walls pressed together) 4 points; a finished point a dark dot. Below a
% cut of 0 the original corners are moved outward along their paths.
% Past the last event nothing is left to draw.
if thisCut > cut_distance(end) + 1E-12
	return
end
thisDepth = find(cut_distance <= thisCut + 1E-12, 1, 'last');
if isempty(thisDepth)
	thisDepth = 1; % a negative cut: grow the original shape outward
end
edgeColor = [0.03 0.19 0.42];
for ith_piece = 1:numel(vertexSkeleton(thisDepth).polytope)
	thisPiece = vertexSkeleton(thisDepth).polytope(ith_piece);
	movedVertices = thisPiece.Vertices + thisPiece.vector_direction_of_unit_cut*(thisCut - cut_distance(thisDepth));
	if isempty(thisPiece.Faces)
		plot(demoAxes, movedVertices(:,1), movedVertices(:,2), 'o', 'MarkerSize', 6, ...
			'MarkerFaceColor', edgeColor, 'MarkerEdgeColor', 'none', 'HandleVisibility', 'off');
		continue
	end
	pieceLoops = fcn_VSkel_polytopeLoopsFromFaces(movedVertices, thisPiece.Faces, FigNum=-1);
	flagHasArea = cellfun(@(oneLoop) size(oneLoop,1) > 3, pieceLoops);
	if any(flagHasArea)
		fcn_INTERNAL_fillLoops(demoAxes, pieceLoops(flagHasArea), [0.88 0.93 0.99], '');
		faceWidth = 2;
	else
		faceWidth = 4; % a line segment: two walls together
	end
	for ith_face = 1:size(thisPiece.Faces,1)
		faceEnds = movedVertices(thisPiece.Faces(ith_face,:),:);
		plot(demoAxes, faceEnds(:,1), faceEnds(:,2), '-', 'Color', edgeColor, 'LineWidth', faceWidth, 'HandleVisibility', 'off');
	end
end
end % Ends fcn_INTERNAL_drawShapeAtCut

%% fcn_INTERNAL_fillLoops
function fillHandle = fcn_INTERNAL_fillLoops(demoAxes, shapeLoops, faceColor, legendText)
% Fills a shape: its counter-clockwise loops (outer) minus its clockwise
% loops (holes, left white), using polyshape, with no edge lines; in the
% legend as legendText unless that is ''. polyshape warns when it tidies a
% loop; that is expected here, so the warning is off while it works.
warningState = warning('off', 'MATLAB:polyshape:repairedBySimplify');
outerShape = polyshape();
holeShape = polyshape();
for ith_loop = 1:numel(shapeLoops)
	openLoop = shapeLoops{ith_loop}(1:end-1,:);
	signedArea = 0.5*sum(openLoop(:,1).*openLoop([2:end 1],2) - openLoop([2:end 1],1).*openLoop(:,2));
	if signedArea > 0
		outerShape = union(outerShape, polyshape(openLoop));
	else
		holeShape = union(holeShape, polyshape(openLoop));
	end
end
warning(warningState);
fillHandle = plot(demoAxes, subtract(outerShape, holeShape), 'FaceColor', faceColor, 'FaceAlpha', 1, 'EdgeColor', 'none');
if isempty(legendText)
	set(fillHandle, 'HandleVisibility', 'off');
else
	set(fillHandle, 'DisplayName', legendText);
end
end % Ends fcn_INTERNAL_fillLoops
