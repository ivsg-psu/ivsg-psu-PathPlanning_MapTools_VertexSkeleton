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
%
% 2026_12_18 by Md Arifur Rahman Khandoker (drafted with Claude)
% - panel 6 (summary) rebuilt as assertion-evidence: a claim, and four tiles each drawn by one
%   fcn_VSkel_plotLabels call with its options as the tile's title (card #7, Q185)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - no dashed or dotted lines (they look like road stripes):
%   % the paths when growing outward are solid purple
%   % (VertexSkeleton L009)
% - panel 5 says that the shape can grow past its first outward event
%   % (VertexSkeleton W070)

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

% The U's first outward event, where its gap closes. This demo draws the
% grown shape by moving its own corners, which is right up to there; past it,
% fcn_VSkel_outwardSkeleton gives the shape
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
	sprintf('At %.2f m, its first outward event, the gap of the U closes; the demo starts there. The shape can grow on: fcn_VSkel_outwardSkeleton', firstOutwardCut)}, ...
	numel(cutsOutward), secondsPerStep+0.2, @(demoAxes, stepIndex) fcn_INTERNAL_drawStep(demoAxes, shapeU, cutsOutward(stepIndex), originalGray, ...
	{'VertexLabels', true, 'LabelTracking', 'original', 'CutLabel', 'both', 'CutLabelRange', cutsOutward([1 end])}));
% Panel 6, the summary: one tile per behaviour of panels 2-5, each on the
% shape that panel used, at one telling cut. Each row: the shape, the cut,
% the options for fcn_VSkel_plotLabels (besides VertexLabels and
% EdgeLabels, which every tile has), the tile's title, and those options
% as text (shown under the title, to copy).
summaryTiles = {
	twoRooms, 1.0, {'LabelTracking', 'original', 'CutLabel', 'both'}, ...
		'Panel 2: labels stay on the original shape', 'LabelTracking=''original'', CutLabel=''both''';
	randomConvex, cutsConvex(6), {'LabelTracking', 'inherit'}, ...
		'Panel 3: labels move with the shape as corners merge', 'LabelTracking=''inherit''';
	twoRooms, 1.0, {'LabelTracking', 'inherit', 'LabelShrink', true}, ...
		'Panel 4: after a split, labels move and shrink', 'LabelTracking=''inherit'', LabelShrink=true';
	shapeU, firstOutwardCut, {'LabelTracking', 'original', 'CutLabel', 'both'}, ...
		'Panel 5: a negative cut grows the shape outward', 'LabelTracking=''original'', CutLabel=''both'''};
% (the U at its first outward event, -1.00 m, where panel 5 starts: the
% outward paths are long enough to see; the gap has closed to a slit)
% Each line is kept under about 105 characters, so it fits on one line of
% the narration (the tiles are placed under the narration's measured height)
summaryLines = {'Summary: V (corner) and E (wall) labels keep track of each corner and wall as the shape changes';
	'Each tile repeats one earlier panel: shrinking (2), corners merging (3), a split (4), growing outward (5)';
	'Under each title: the plotting options for that tile (every tile also uses VertexLabels=true, EdgeLabels=true)'};
summaryStepLines = {'Under two tiles: c = how far the walls have moved in (negative: out); e = how much further until the shape vanishes'};
panels(end+1) = fcn_INTERNAL_panel(summaryLines, ...
	1, secondsPerPanel+5, @(demoAxes, stepIndex) fcn_INTERNAL_drawSummary(demoAxes, summaryTiles, originalGray, ...
	[summaryLines; summaryStepLines], summaryStepLines));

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
demoAxes.Toolbar.Visible = 'on'; % panel 6 (the summary's tiles) turns it off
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
function stepLines = fcn_INTERNAL_drawSummary(demoAxes, summaryTiles, originalGray, narrationLines, stepLines)
% The evidence for the summary's claim: four tiles, one per behaviour of
% panels 2-5, each on that panel's shape at one cut, drawn by one
% fcn_VSkel_plotLabels call. summaryTiles has one row per tile: the shape,
% the cut, the options (besides VertexLabels and EdgeLabels), the title,
% and the options as text for the line under the title. The tiles are
% axes with the Tag 'demoPanels_tile' (fcn_VSkel_demoPanels deletes them
% before the next step and shows demoAxes again).

% The tiles fill the space from just under the narration's text down to
% the button strip (this panel has no legend, so the legend band is free),
% two by two, in pixels: room above each tile for its two title lines,
% and below it for the c and e line. narrationLines is the text the
% narration box will hold (the panel's Lines and stepLines); its height is
% measured with a copy of that box, so the tiles start right under it.
demoFigure = ancestor(demoAxes, 'figure');
plotBox = getpixelposition(demoAxes);
set(demoAxes, 'Visible', 'off');
demoAxes.Toolbar.Visible = 'off'; % its button would sit on tile 2's title (fcn_INTERNAL_drawStep turns it back on)
figureBox = getpixelposition(demoFigure);
buttonStrip = findobj(demoFigure, 'Tag', 'demoPanels_strip');
if isempty(buttonStrip)
	areaBottom = plotBox(2);
else
	stripBox = getpixelposition(buttonStrip(1));
	areaBottom = stripBox(2) + stripBox(4) + 10;
end
areaTop = plotBox(2) + plotBox(4);
narrationBox = findall(demoFigure, 'Tag', 'demoPanels_narration');
if ~isempty(narrationBox)
	boxPosition = get(narrationBox(1), 'Position'); % normalized
	measureBox = annotation(demoFigure, 'textbox', boxPosition, 'String', narrationLines, ...
		'FontSize', get(narrationBox(1), 'FontSize'), 'EdgeColor', 'none', 'Interpreter', 'none', ...
		'Visible', 'off', 'FitBoxToText', 'on');
	drawnow;
	measuredBox = get(measureBox, 'Position');
	delete(measureBox);
	narrationBottom = (boxPosition(2) + boxPosition(4))*figureBox(4) - measuredBox(4)*figureBox(4);
	areaTop = max(areaTop, narrationBottom - 6);
end
titleRoom = 38;    % two title lines
cutLineRoom = 24;  % the c and e line under a tile
legendRoom = 34;   % the shared legend, one row, at the bottom
sideMargin = 20;
columnGap = 30;
areaBottom = areaBottom + legendRoom;
tileWidth = (figureBox(3) - 2*sideMargin - columnGap)/2;
tileHeight = (areaTop - areaBottom - 2*(titleRoom + cutLineRoom))/2;
colors = fcn_INTERNAL_summaryColors(originalGray);
for ith_tile = 1:size(summaryTiles,1)
	[thisShape, tileCut, tileOptions, tileTitle, tileOptionsText] = summaryTiles{ith_tile,:};
	allPoints = vertcat(thisShape.Loops{:});
	margin = 1.2 + max(-tileCut, 0); % more room when the shape is grown outward
	tileRow = ceil(ith_tile/2);
	tileColumn = ith_tile - 2*(tileRow-1);
	tileBottom = areaTop - tileRow*(titleRoom + tileHeight) - (tileRow-1)*cutLineRoom;
	tilePosition = [sideMargin + (tileColumn-1)*(tileWidth + columnGap), tileBottom, tileWidth, tileHeight];
	flagGrown = tileCut < 0;
	titleAxes = [];
	if flagGrown
		% A grown shape's outward paths are short: the left 58% of the slot
		% shows the whole shape, the right part a zoom on one corner. The
		% titles go on an empty axes the size of the whole slot, so they
		% stay centered over both
		titleAxes = fcn_INTERNAL_tileAxes(demoFigure, tilePosition);
		set(titleAxes, 'Visible', 'off');
		zoomPosition = [tilePosition(1) + 0.62*tileWidth, tilePosition(2), 0.38*tileWidth, tilePosition(4)];
		tilePosition(3) = 0.58*tileWidth;
	end
	tileAxes = fcn_INTERNAL_tileAxes(demoFigure, tilePosition);
	if isempty(titleAxes)
		titleAxes = tileAxes;
	end
	fcn_INTERNAL_drawSummaryLayers(tileAxes, thisShape, tileCut, colors, 1.5);
	axis(tileAxes, 'equal');
	axis(tileAxes, [min(allPoints(:,1))-margin max(allPoints(:,1))+margin min(allPoints(:,2))-margin max(allPoints(:,2))+margin]);
	fcn_VSkel_plotLabels(thisShape.Cuts, thisShape.Skeleton, tileCut, 'VertexLabels', true, 'EdgeLabels', true, ...
		tileOptions{:}, Axes=tileAxes, FigNum=-1);
	% Two title lines: what the tile shows, then its options in a
	% fixed-width font (the code to copy) as the subtitle
	[titleHandle, subtitleHandle] = title(titleAxes, tileTitle, tileOptionsText, 'Interpreter', 'none');
	set(titleHandle, 'FontWeight', 'bold', 'FontSize', 10, 'Visible', 'on');
	set(subtitleHandle, 'FontName', get(groot, 'FixedWidthFontName'), 'FontSize', 9, 'Color', [0.2 0.2 0.2], 'Visible', 'on');
	if flagGrown
		% The zoom: corner 2 of the original shape (V_2), from the original
		% corner out to the grown one, with some room around both
		firstPiece = thisShape.Skeleton(1).polytope(1);
		zoomCorner = 2;
		cornerStart = firstPiece.Vertices(zoomCorner,:);
		cornerEnd = cornerStart + firstPiece.vector_direction_of_unit_cut(zoomCorner,:)*tileCut;
		zoomCenter = (cornerStart + cornerEnd)/2;
		zoomHalf = 0.75*max(abs(cornerEnd - cornerStart)) + 0.35;
		zoomBox = [zoomCenter(1)-zoomHalf zoomCenter(1)+zoomHalf zoomCenter(2)-zoomHalf zoomCenter(2)+zoomHalf];
		% Where the zoom is, marked on the whole shape
		plot(tileAxes, zoomBox([1 2 2 1 1]), zoomBox([3 3 4 4 3]), '-', 'Color', [0 0 0], 'LineWidth', 1, 'HandleVisibility', 'off');
		zoomAxes = fcn_INTERNAL_tileAxes(demoFigure, zoomPosition);
		fcn_INTERNAL_drawSummaryLayers(zoomAxes, thisShape, tileCut, colors, 2.5);
		axis(zoomAxes, 'equal');
		axis(zoomAxes, zoomBox);
		set(zoomAxes, 'XColor', [0 0 0], 'YColor', [0 0 0], 'LineWidth', 1);
		text(zoomAxes, cornerStart(1), cornerStart(2), sprintf('  V_%d', zoomCorner), 'Color', colors.Path, ...
			'FontWeight', 'bold', 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right', 'Clipping', 'on');
		% Its caption inside, at the bottom (beyond the grown shape, so on white)
		text(zoomAxes, 0.5, 0.04, {sprintf('Zoom on corner V%d', zoomCorner), '(the black box)'}, 'Units', 'normalized', ...
			'FontSize', 9, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Interpreter', 'none');
	end
end

% One legend for every tile, centered in the band at the bottom; made of
% stand-in lines (NaN data) in the last tile, so it shows each kind of mark
% once
legendHandles = [ ...
	fill(tileAxes, NaN, NaN, colors.OriginalArea, 'EdgeColor', 'none', 'DisplayName', 'Original area'), ...
	plot(tileAxes, NaN, NaN, '-', 'Color', colors.Boundary, 'LineWidth', 1.5, 'DisplayName', 'Original boundary'), ...
	fill(tileAxes, NaN, NaN, colors.ShapeFill, 'EdgeColor', colors.ShapeEdge, 'LineWidth', 2, 'DisplayName', 'Shape at this cut'), ...
	plot(tileAxes, NaN, NaN, '-', 'Color', colors.Path, 'LineWidth', 1.5, 'DisplayName', 'Skeleton (shrinking)'), ...
	plot(tileAxes, NaN, NaN, '-', 'Color', [0.55 0.20 0.70], 'LineWidth', 2, 'DisplayName', 'Paths when growing outward')];
legendHandle = legend(tileAxes, legendHandles, 'Orientation', 'horizontal', 'NumColumns', numel(legendHandles), 'FontSize', 8.5, ...
	'AutoUpdate', 'off', 'Location', 'none');
set(legendHandle, 'Units', 'pixels');
legendBox = get(legendHandle, 'Position');
set(legendHandle, 'Position', [(figureBox(3) - legendBox(3))/2, areaBottom - legendRoom + (legendRoom - legendBox(4))/2, legendBox(3), legendBox(4)]);
end % Ends fcn_INTERNAL_drawSummary

%% fcn_INTERNAL_summaryColors
function colors = fcn_INTERNAL_summaryColors(originalGray)
% The colours of panel 6, one place, so the tiles, the zoom and the legend agree
colors.OriginalArea = originalGray;
colors.Boundary = [0.13 0.55 0.13];   % green: apart from the orange paths and the dark blue shape
colors.ShapeFill = [0.88 0.93 0.99];  % as fcn_INTERNAL_drawShapeAtCut
colors.ShapeEdge = [0.03 0.19 0.42];  % as fcn_INTERNAL_drawShapeAtCut
colors.Path = [0.9 0.4 0.1];          % the skeleton's orange
end % Ends fcn_INTERNAL_summaryColors

%% fcn_INTERNAL_tileAxes
function tileAxes = fcn_INTERNAL_tileAxes(demoFigure, pixelPosition)
% One tile of panel 6: an axes at pixelPosition (then normalized, so it
% follows the figure if it is resized), Tag 'demoPanels_tile' (so
% fcn_VSkel_demoPanels deletes it before the next step), no toolbar, no
% ticks, hold on
tileAxes = axes(demoFigure, 'Units', 'pixels', 'InnerPosition', pixelPosition, 'Tag', 'demoPanels_tile');
set(tileAxes, 'Units', 'normalized');
tileAxes.Toolbar.Visible = 'off';
hold(tileAxes, 'on');
set(tileAxes, 'XTick', [], 'YTick', [], 'Box', 'on');
end % Ends fcn_INTERNAL_tileAxes

%% fcn_INTERNAL_drawSummaryLayers
function fcn_INTERNAL_drawSummaryLayers(tileAxes, thisShape, tileCut, colors, outwardWidth)
% Panel 6's picture of one shape at one cut, without labels: the original
% area gray; the skeleton of shrinking solid orange (up to the cut); the
% shape at the cut pale blue with dark blue edges; for a negative cut, the
% corners' outward paths purple (outwardWidth points); last, the
% original boundary solid green, so a grown shape does not hide it
fcn_INTERNAL_fillLoops(tileAxes, thisShape.Loops, colors.OriginalArea, '');
fcn_INTERNAL_drawSkeleton(tileAxes, thisShape.Cuts, thisShape.Skeleton, max(tileCut, 0), colors.Path);
fcn_INTERNAL_drawShapeAtCut(tileAxes, thisShape.Cuts, thisShape.Skeleton, tileCut);
if tileCut < 0
	outwardHandles = fcn_INTERNAL_drawOutwardPaths(tileAxes, thisShape.Skeleton, tileCut);
	set(outwardHandles, 'LineWidth', outwardWidth);
end
for ith_loop = 1:numel(thisShape.Loops)
	plot(tileAxes, thisShape.Loops{ith_loop}(:,1), thisShape.Loops{ith_loop}(:,2), '-', 'Color', colors.Boundary, 'LineWidth', 1.5, 'HandleVisibility', 'off');
end
end % Ends fcn_INTERNAL_drawSummaryLayers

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

%% fcn_INTERNAL_drawOutwardPaths
function lineHandles = fcn_INTERNAL_drawOutwardPaths(demoAxes, vertexSkeleton, negativeCut)
% For a negative cut (the shape grown outward): draws the path of every
% original corner out to where it is at negativeCut, in purple
% (1.5 points), as one line with NaN gaps. The paths are those of the
% skeleton's first depth, run backward. Out of the legend.
pathStarts = zeros(0,2);
pathEnds = zeros(0,2);
for ith_piece = 1:numel(vertexSkeleton(1).polytope)
	thisPiece = vertexSkeleton(1).polytope(ith_piece);
	pathStarts = [pathStarts; thisPiece.Vertices]; %#ok<AGROW>
	pathEnds = [pathEnds; thisPiece.Vertices + thisPiece.vector_direction_of_unit_cut*negativeCut]; %#ok<AGROW>
end
lineHandles = gobjects(1,0);
if isempty(pathStarts)
	return
end
xValues = [pathStarts(:,1) pathEnds(:,1) nan(size(pathStarts,1),1)]';
yValues = [pathStarts(:,2) pathEnds(:,2) nan(size(pathStarts,1),1)]';
lineHandles = plot(demoAxes, xValues(:), yValues(:), '-', 'Color', [0.55 0.20 0.70], 'LineWidth', 1.5, 'HandleVisibility', 'off');
end % Ends fcn_INTERNAL_drawOutwardPaths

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
