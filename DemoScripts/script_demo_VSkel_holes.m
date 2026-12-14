%% script_demo_VSkel_holes
% Demo: the vertex skeleton of shapes with holes. A hole is a clockwise
% loop inside the outline; its walls move into the material, so the hole
% grows. Where a hole reaches another wall, the two loops join; where it
% reaches walls on both sides, the shape splits. Three shapes: a convex
% outline with a convex (rectangular) hole, a convex outline with a
% non-convex (L-shaped) hole, and a non-convex (L-shaped) outline with a
% hole.
%
% How to run: first run script_demo_VSkel from the repo root (it puts
% this repo's folders on the path), then either choose this demo from its
% menu, or type:
%       script_demo_VSkel_holes
% To open it at a given panel (an explanation file names panels), set
% demoStartPanel first, for example:
%       demoStartPanel = 6; script_demo_VSkel_holes
%
% It shows its work in one figure of panels, with buttons along the bottom
% to go back and forward (fcn_VSkel_demoPanels); the title narrates each
% panel and gives "Panel 3 of 11, step 7 of 52". It prints nothing to the
% Command Window. It plays by itself, then waits until the figure is
% closed. Colours: the original shape is light gray, the shape at the
% present cut blue, the skeleton orange; white is everything that is not
% the shape, outside it and in its holes.
% Explanation: Documents/Documentation_VSkel_DemoExplanation_holes.md
%
% This script was written on 2026_12_14 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v1.0 (2026-12-06)

% REVISION HISTORY:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - wrote the demo (VertexSkeleton W019, item 3 of Sean's list)
% - the pilot of Sean's review (W021, W024, Q042 A, D026): a list of
%   % panels shown by fcn_VSkel_demoPanels, with back and forward buttons
%   % and a panel and step count; the original shape light gray, the
%   % shrinking shape blue, holes and outside white, holes outlined black
% - Sean's review of the pilot (T005, D027): larger red loop-direction
%   % arrows; a line segment drawn as thick as the two walls that made it,
%   % and a finished point as a dot of that width; pauses about 2/3

% TO-DO:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
% The reader can pause, step back or slow down at any time, so the pauses
% are short (about 2/3 of the first version's; Sean, D027)
secondsPerPanel = 2.5;        % how long a still panel shows while playing
secondsPerAnimation = 8;      % how long each shrinking animation plays
originalGray = 0.93*[1 1 1];  % the original shape's area (Q042 A)

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VSkel_demoPanels','file')
	error('Run script_demo_VSkel first, from the repo root: it puts this repo''s folders on the path.');
end

%% The goal, and where to start
% The menu sets demoMenuChoice just before it runs this script, so the
% figure carries the option's number. A reader may set demoStartPanel to
% open at a given panel.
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
goalText = sprintf('%s: shapes with holes: holes grow, join the walls, and split the shape', demoLabel);

%% The three shapes
% A shape with holes is a cell array of closed loops: the outline first,
% counter-clockwise, then each hole, clockwise. Two shapes come from the
% library's test shapes; the L-shaped hole is written out here.
ringLoops = fcn_VSkel_loadTestShape('ring');
lHoleLoops = {[0 0; 12 0; 12 8; 0 8; 0 0], ...           % the outline, counter-clockwise
	[3 2; 3 6; 5 6; 5 4; 8 4; 8 2; 3 2]};                % an L-shaped hole, clockwise
holeInLLoops = fcn_VSkel_loadTestShape('hole in an L');
allShapes = {ringLoops, lHoleLoops, holeInLLoops};
setupLines = {
	'Step 1: a convex outline (10 x 5 m) with a convex hole (2 x 3 m); the arrows show each loop''s direction';
	'Step 2: a convex outline (12 x 8 m) with a NON-convex, L-shaped hole';
	'Step 3: a NON-convex outline (an L, arms 4 m wide) with a small hole near its corner'};
afterLines = {
	{'Step 1: the hole grew until it met the top and bottom walls at once (cut 0.5 m): the hole JOINED the outline';
	'and the ring SPLIT into two rooms; the thin strips above and below the hole were left as lines'};
	{'Step 2: the L-shaped hole grew; its inward corner moved fastest. The hole met the bottom and top walls at 1 m,';
	'cutting the shape into pieces, each then shrinking on its own as a shape without holes'};
	{'Step 3: the hole joined the bottom wall first (cut 0.5 m), then its corner met the L''s inward corner:';
	'joins and splits happen in any order, and each piece goes on shrinking on its own'}};

%% The skeletons, and the timing of each animation
% Each skeleton is found once; every panel below draws from it. The
% animation's timing comes from fcn_VSkel_animateVertexSkeleton (FigNum=-1
% gives only the frame cuts and delays): steady shrinking, a short pause
% where corners merge, a longer one where the number of pieces changes.
shapeData = struct('Loops', allShapes, 'Cuts', [], 'Skeleton', [], 'FrameCuts', [], 'FrameDelays', [], 'EventLines', []);
for ith_shape = 1:numel(allShapes)
	[shapeData(ith_shape).Cuts, shapeData(ith_shape).Skeleton] = fcn_VSkel_polytopeFindVertexSkeleton(allShapes{ith_shape});
	[shapeData(ith_shape).FrameCuts, shapeData(ith_shape).FrameDelays] = fcn_VSkel_animateVertexSkeleton( ...
		shapeData(ith_shape).Cuts, shapeData(ith_shape).Skeleton, ...
		TotalSeconds=secondsPerAnimation, ShortPause=0.8, LongPause=1.7, EndHold=0.3, Nframes=50, FigNum=-1);
	shapeData(ith_shape).EventLines = fcn_INTERNAL_describeEvents(shapeData(ith_shape).Cuts, shapeData(ith_shape).Skeleton);
end

%% The panels
% Each panel: its narration (Lines), its number of steps, how long each
% step shows while playing, and the function that draws it from scratch.
panels = struct('Lines', {}, 'Nsteps', {}, 'Seconds', {}, 'DrawFcn', {});
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Goal: see how holes change the skeleton: a hole''s walls move into the material, so the hole grows'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawOriginal(demoAxes, ringLoops, originalGray, false));
for ith_shape = 1:numel(allShapes)
	thisShape = shapeData(ith_shape);
	% The shape, with each loop's direction
	panels(end+1) = fcn_INTERNAL_panel( ...
		{setupLines{ith_shape}; 'The outline runs counter-clockwise and the hole clockwise: the shape is always on the left of the arrows'}, ...
		1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawOriginal(demoAxes, thisShape.Loops, originalGray, true)); %#ok<SAGROW>
	% The shape shrinking, one step per frame
	panels(end+1) = fcn_INTERNAL_panel( ...
		{sprintf('Step %.0f: shrinking; the hole grows as the outline moves in', ith_shape)}, ...
		numel(thisShape.FrameCuts), thisShape.FrameDelays, ...
		@(demoAxes, stepIndex) fcn_INTERNAL_drawFrame(demoAxes, thisShape, stepIndex, originalGray)); %#ok<SAGROW>
	% What happened, over the whole skeleton
	panels(end+1) = fcn_INTERNAL_panel(afterLines{ith_shape}, 1, secondsPerPanel, ...
		@(demoAxes, stepIndex) fcn_INTERNAL_drawFrame(demoAxes, thisShape, numel(thisShape.FrameCuts), originalGray)); %#ok<SAGROW>
end
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Summary: a hole is a clockwise loop; it grows, JOINS the outline (or another hole) where it reaches it,';
	'and SPLITS the shape where it reaches walls on both sides. Next: what to do when holes are drawn wrongly.'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawSummary(demoAxes, shapeData, originalGray));

%% Show the panels
% Plays them in order; the buttons along the bottom go back and forward
fcn_VSkel_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VSkel_holes', StartPanel=startPanel);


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

%% fcn_INTERNAL_drawOriginal
function stepLines = fcn_INTERNAL_drawOriginal(demoAxes, shapeLoops, originalGray, flagArrows)
% The shape as given: its area light gray, its walls black (holes too:
% a hole's edges are walls), with arrows showing each loop's direction
% when flagArrows is true
fcn_INTERNAL_fillLoops(demoAxes, shapeLoops, originalGray, 'The shape (light gray)');
fcn_INTERNAL_drawWalls(demoAxes, shapeLoops, flagArrows);
fcn_INTERNAL_setLimits(demoAxes, shapeLoops);
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal');
stepLines = {};
end % Ends fcn_INTERNAL_drawOriginal

%% fcn_INTERNAL_drawFrame
function stepLines = fcn_INTERNAL_drawFrame(demoAxes, thisShape, stepIndex, originalGray)
% One frame of the shrinking: the original area light gray, the skeleton
% so far orange, the shape at this cut blue, the original walls black on
% top. The step line gives the cut and the latest event.
thisCut = thisShape.FrameCuts(stepIndex);
fcn_INTERNAL_fillLoops(demoAxes, thisShape.Loops, originalGray, 'Original shape');
skeletonHandles = fcn_INTERNAL_drawSkeleton(demoAxes, thisShape.Cuts, thisShape.Skeleton, thisCut);
if ~isempty(skeletonHandles)
	set(skeletonHandles(1), 'HandleVisibility', 'on', 'DisplayName', 'Skeleton so far');
end
fcn_INTERNAL_drawShapeAtCut(demoAxes, thisShape.Cuts, thisShape.Skeleton, thisCut);
plot(demoAxes, NaN, NaN, 's', 'MarkerSize', 10, 'MarkerFaceColor', [0.7 0.82 0.95], 'MarkerEdgeColor', [0 0.25 0.6], ...
	'DisplayName', 'Shape at this cut'); % a legend entry for the blue pieces
fcn_INTERNAL_drawWalls(demoAxes, thisShape.Loops, false);
fcn_INTERNAL_setLimits(demoAxes, thisShape.Loops);
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal');
% The latest event at or before this cut
eventIndex = find(thisShape.Cuts(2:end) <= thisCut + 1E-9*max(1,thisCut), 1, 'last');
if isempty(eventIndex)
	latestEvent = 'Latest event: none yet';
else
	latestEvent = sprintf('Latest event, at cut %.3f m: %s', thisShape.Cuts(eventIndex+1), thisShape.EventLines{eventIndex});
end
stepLines = {sprintf('Now at cut %.2f m.   %s', thisCut, latestEvent)};
end % Ends fcn_INTERNAL_drawFrame

%% fcn_INTERNAL_drawSummary
function stepLines = fcn_INTERNAL_drawSummary(demoAxes, shapeData, originalGray)
% The three shapes side by side, each with its whole skeleton
shapeOffsets = [0 2.5; 12 0; 26 -1];
for ith_shape = 1:numel(shapeData)
	shiftedLoops = cellfun(@(oneLoop) oneLoop + shapeOffsets(ith_shape,:), shapeData(ith_shape).Loops, 'UniformOutput', false);
	shiftedSkeleton = shapeData(ith_shape).Skeleton;
	for ith_depth = 1:numel(shiftedSkeleton)
		for ith_piece = 1:numel(shiftedSkeleton(ith_depth).polytope)
			shiftedSkeleton(ith_depth).polytope(ith_piece).Vertices = shiftedSkeleton(ith_depth).polytope(ith_piece).Vertices + shapeOffsets(ith_shape,:);
		end
	end
	fillHandle = fcn_INTERNAL_fillLoops(demoAxes, shiftedLoops, originalGray, 'The shapes');
	skeletonHandles = fcn_INTERNAL_drawSkeleton(demoAxes, shapeData(ith_shape).Cuts, shiftedSkeleton, shapeData(ith_shape).Cuts(end));
	wallHandles = fcn_INTERNAL_drawWalls(demoAxes, shiftedLoops, false);
	if 1==ith_shape
		set(skeletonHandles(1), 'HandleVisibility', 'on', 'DisplayName', 'Vertex skeleton');
	else
		set([fillHandle wallHandles], 'HandleVisibility', 'off');
	end
end
axis(demoAxes, 'equal');
axis(demoAxes, [-1 37 -2 10]);
grid(demoAxes, 'on');
xlabel(demoAxes, 'x (m)');
ylabel(demoAxes, 'y (m)');
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal');
stepLines = {};
end % Ends fcn_INTERNAL_drawSummary

%% fcn_INTERNAL_drawWalls
function wallHandles = fcn_INTERNAL_drawWalls(demoAxes, shapeLoops, flagArrows)
% Every loop's walls in black, the outline and the holes alike (one legend
% entry); with flagArrows, a large red arrow along the middle of each edge
% shows the loop's direction
wallHandles = gobjects(1, numel(shapeLoops));
for ith_loop = 1:numel(shapeLoops)
	thisLoop = shapeLoops{ith_loop};
	wallHandles(ith_loop) = plot(demoAxes, thisLoop(:,1), thisLoop(:,2), '-', 'Color', [0 0 0], 'LineWidth', 2, ...
		'DisplayName', 'Walls (outline and hole)');
	if ith_loop > 1
		set(wallHandles(ith_loop), 'HandleVisibility', 'off');
	end
	if flagArrows
		arrowHandle = fcn_INTERNAL_drawEdgeArrows(demoAxes, thisLoop);
		if 1==ith_loop
			set(arrowHandle, 'HandleVisibility', 'on', 'DisplayName', 'Loop direction (shape on its left)');
		end
	end
end
end % Ends fcn_INTERNAL_drawWalls

%% fcn_INTERNAL_drawEdgeArrows
function shaftHandle = fcn_INTERNAL_drawEdgeArrows(demoAxes, thisLoop)
% One arrow per edge, centred on the edge's middle and pointing along the
% loop: a thick red shaft and a filled triangular head, sized in meters
% (up to 1.4 m long, but at most 60% of the edge) so it reads clearly at
% any size of figure. Returns the shafts' line (one line, NaN gaps).
arrowColor = [0.8 0 0];
edgeStarts = thisLoop(1:end-1,:);
edgeVectors = diff(thisLoop,1,1);
edgeLengths = vecnorm(edgeVectors,2,2);
edgeDirections = edgeVectors./edgeLengths;
edgeNormals = [-edgeDirections(:,2) edgeDirections(:,1)];
edgeMiddles = edgeStarts + edgeVectors/2;
arrowLengths = min(1.4, 0.6*edgeLengths);
headLengths = min(0.5, 0.4*arrowLengths);
headHalfWidths = 0.6*headLengths;
arrowTips = edgeMiddles + edgeDirections.*arrowLengths/2;
arrowTails = edgeMiddles - edgeDirections.*arrowLengths/2;
headBases = arrowTips - edgeDirections.*headLengths;
% The shafts, tail to the head's base
xValues = [arrowTails(:,1) headBases(:,1) nan(size(arrowTails,1),1)]';
yValues = [arrowTails(:,2) headBases(:,2) nan(size(arrowTails,1),1)]';
shaftHandle = plot(demoAxes, xValues(:), yValues(:), '-', 'Color', arrowColor, 'LineWidth', 3, 'HandleVisibility', 'off');
% The heads, one triangle per edge (columns of the patch)
headX = [arrowTips(:,1) headBases(:,1)+edgeNormals(:,1).*headHalfWidths headBases(:,1)-edgeNormals(:,1).*headHalfWidths]';
headY = [arrowTips(:,2) headBases(:,2)+edgeNormals(:,2).*headHalfWidths headBases(:,2)-edgeNormals(:,2).*headHalfWidths]';
patch(demoAxes, headX, headY, arrowColor, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end % Ends fcn_INTERNAL_drawEdgeArrows

%% fcn_INTERNAL_setLimits
function fcn_INTERNAL_setLimits(demoAxes, shapeLoops)
% Equal axes, a grid, and a 1 m margin around the shape
allPoints = vertcat(shapeLoops{:});
axis(demoAxes, 'equal');
axis(demoAxes, [min(allPoints(:,1))-1 max(allPoints(:,1))+1 min(allPoints(:,2))-1 max(allPoints(:,2))+1]);
grid(demoAxes, 'on');
xlabel(demoAxes, 'x (m)');
ylabel(demoAxes, 'y (m)');
end % Ends fcn_INTERNAL_setLimits

%% fcn_INTERNAL_describeEvents
function eventLines = fcn_INTERNAL_describeEvents(cut_distance, vertexSkeleton)
% One line of text per event (each cut distance after the first), from
% the counts before and after it: pieces with area, line segments, holes,
% and moving corners
Ndepths = numel(cut_distance);
counts = zeros(Ndepths,4); % [pieces with area, lines, holes, moving corners]
for ith_depth = 1:Ndepths
	for ith_piece = 1:numel(vertexSkeleton(ith_depth).polytope)
		thisPiece = vertexSkeleton(ith_depth).polytope(ith_piece);
		if isempty(thisPiece.Faces)
			continue % a finished point
		end
		Nvertices = size(thisPiece.Vertices,1);
		counts(ith_depth,4) = counts(ith_depth,4) + Nvertices;
		if 2==Nvertices
			counts(ith_depth,2) = counts(ith_depth,2) + 1;
		else
			pieceLoops = fcn_VSkel_polytopeLoopsFromFaces(thisPiece.Vertices, thisPiece.Faces, FigNum=-1);
			NloopsWithArea = sum(cellfun(@(oneLoop) size(oneLoop,1) > 3, pieceLoops));
			counts(ith_depth,1) = counts(ith_depth,1) + 1;
			counts(ith_depth,3) = counts(ith_depth,3) + max(NloopsWithArea-1, 0);
		end
	end
end
countNames = {'piece(s) with area', 'line(s)', 'hole(s)'};
eventLines = cell(Ndepths-1,1);
for ith_event = 1:Ndepths-1
	before = counts(ith_event,:);
	after = counts(ith_event+1,:);
	if all(0==after(1:2))
		eventLines{ith_event} = 'the last piece shrank to a point';
		continue
	end
	changes = {};
	for ith_count = 1:3
		if after(ith_count) ~= before(ith_count)
			changes{end+1} = sprintf('%.0f %s (was %.0f)', after(ith_count), countNames{ith_count}, before(ith_count)); %#ok<AGROW>
		end
	end
	if isempty(changes)
		changes = {sprintf('corners merged: %.0f moving corners (was %.0f)', after(4), before(4))};
	end
	eventLines{ith_event} = strjoin(changes, ', ');
end
end % Ends fcn_INTERNAL_describeEvents

%% fcn_INTERNAL_drawSkeleton
function lineHandles = fcn_INTERNAL_drawSkeleton(demoAxes, cut_distance, vertexSkeleton, upToCut)
% Draws the path of every corner from the start up to the cut upToCut, in
% orange, as one line with NaN gaps (so even a large skeleton draws
% quickly), kept out of the legend unless the caller names it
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
if ~isempty(pathStarts)
	xValues = [pathStarts(:,1) pathEnds(:,1) nan(size(pathStarts,1),1)]';
	yValues = [pathStarts(:,2) pathEnds(:,2) nan(size(pathStarts,1),1)]';
	lineHandles = plot(demoAxes, xValues(:), yValues(:), '-', 'Color', [0.9 0.4 0.1], 'LineWidth', 1.5, 'HandleVisibility', 'off');
end
end % Ends fcn_INTERNAL_drawSkeleton

%% fcn_INTERNAL_drawShapeAtCut
function fcn_INTERNAL_drawShapeAtCut(demoAxes, cut_distance, vertexSkeleton, thisCut)
% Draws every piece of the shape at the cut thisCut in blue: pieces with
% area filled light blue with dark-blue edges (holes left white). A line
% segment is two walls pressed together, so it is drawn as thick as both
% walls (twice the edge width); a finished point is a dot of that same
% width (Sean, D027), so a collapsed piece still reads as part of the
% shape, not as a skeleton line.
thisDepth = find(cut_distance <= thisCut + 1E-12, 1, 'last');
edgeColor = [0 0.25 0.6];
edgeWidth = 3;                % line width (in points) of one wall of the shape at this cut
collapsedWidth = 2*edgeWidth; % two walls together: line segments, and the dots' diameter
for ith_piece = 1:numel(vertexSkeleton(thisDepth).polytope)
	thisPiece = vertexSkeleton(thisDepth).polytope(ith_piece);
	movedVertices = thisPiece.Vertices + thisPiece.vector_direction_of_unit_cut*(thisCut - cut_distance(thisDepth));
	if isempty(thisPiece.Faces)
		% A finished point: a filled dot whose diameter (MarkerSize, in
		% points) equals the line segment's width
		plot(demoAxes, movedVertices(:,1), movedVertices(:,2), 'o', 'MarkerSize', collapsedWidth, ...
			'MarkerFaceColor', edgeColor, 'MarkerEdgeColor', 'none', 'HandleVisibility', 'off');
		continue
	end
	pieceLoops = fcn_VSkel_polytopeLoopsFromFaces(movedVertices, thisPiece.Faces, FigNum=-1);
	flagHasArea = cellfun(@(oneLoop) size(oneLoop,1) > 3, pieceLoops);
	if any(flagHasArea)
		fcn_INTERNAL_fillLoops(demoAxes, pieceLoops(flagHasArea), [0.7 0.82 0.95], '');
	end
	for ith_loop = 1:numel(pieceLoops)
		if flagHasArea(ith_loop)
			loopWidth = edgeWidth;
		else
			loopWidth = collapsedWidth; % a line segment: two walls together
		end
		plot(demoAxes, pieceLoops{ith_loop}(:,1), pieceLoops{ith_loop}(:,2), '-', 'Color', edgeColor, 'LineWidth', loopWidth, ...
			'HandleVisibility', 'off');
	end
end
end % Ends fcn_INTERNAL_drawShapeAtCut

%% fcn_INTERNAL_fillLoops
function fillHandle = fcn_INTERNAL_fillLoops(demoAxes, shapeLoops, faceColor, legendText)
% Fills a shape: its counter-clockwise loops (outer) minus its clockwise
% loops (holes, left white), using polyshape, with no edge lines; in the
% legend as legendText unless that is ''. polyshape warns when it tidies a
% loop (for example, two vertices at one place where a hole has joined the
% outline); that is expected here, so the warning is off while it works.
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
