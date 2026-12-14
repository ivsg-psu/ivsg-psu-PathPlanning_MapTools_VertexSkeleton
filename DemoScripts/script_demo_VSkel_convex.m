%% script_demo_VSkel_convex
% Demo: what the vertex skeleton is, shown on a convex shape. Every wall
% is worn away (eroded) inward by the same distance, the cut; the corners
% slide inward, and their paths are the vertex skeleton. The demo shows
% that the corners move at different speeds, that the skeleton is exact
% (not an approximation), that each event rests on a circle touching
% three walls, that the skeleton is found once and then gives the shape at
% any cut almost for free, and how the animation pauses at each event.
%
% How to run: first run script_demo_VSkel from the repo root (it puts
% this repo's folders on the path), then either choose this demo from its
% menu, or type:
%       script_demo_VSkel_convex
%
% It shows its work in one figure, whose title narrates each step; it
% prints nothing to the Command Window. The last step waits for a key
% press or click in the figure, or for the figure to be closed.
% Explanation: Documents/Documentation_VSkel_DemoExplanation_convex.md
%
% This script was written on 2026_12_14 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v1.0 (2026-12-06)

% REVISION HISTORY:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - wrote the demo (VertexSkeleton W019, item 1 of Sean's list)

% TO-DO:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 3; % at least 2 s per step, so each step can be read

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VSkel_polytopeFindVertexSkeleton','file')
	error('Run script_demo_VSkel first, from the repo root: it puts this repo''s folders on the path.');
end

%% The goal, in the figure's title
% The menu sets demoMenuChoice just before it runs this script, so the
% figure carries the option's number.
if exist('demoMenuChoice','var')
	demoLabel = sprintf('Demo %s', demoMenuChoice);
	clear demoMenuChoice
else
	demoLabel = 'Demo';
end
goalText = sprintf('%s: what the vertex skeleton is, on a convex shape', demoLabel);

demoFigure = fcn_INTERNAL_openDemoFigure('script_demo_VSkel_convex', goalText);
demoAxes = axes(demoFigure);
hold(demoAxes,'on');
axis(demoAxes,'equal');
grid(demoAxes,'on');
xlabel(demoAxes,'x (m)');
ylabel(demoAxes,'y (m)');
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Goal: see where the corners of a shape go as all its walls are worn away (eroded) inward'}, secondsPerStep);

%% Setup: a convex shape
% A convex shape with six corners and walls of very different lengths (one
% of the library's test shapes). Its corners are given counter-clockwise,
% with the first corner repeated at the end.
shapeLoops = fcn_VSkel_loadTestShape('goofy polytope');
shape = shapeLoops{1};
plot(demoAxes, shape(:,1), shape(:,2), 'k-', 'LineWidth', 2, 'DisplayName', 'The shape');
axis(demoAxes, [-2 12 -1 18]);
legend(demoAxes, 'Location', 'eastoutside');
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Setup: a convex shape with 6 corners, its walls of very different lengths'}, secondsPerStep);

%% Step 1: erosion
% Find the skeleton once; it gives the shape at any cut. Here it is used
% to draw the shape after several cuts.
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(shape);
cutsToShow = 0.5:0.5:4;
for ith_cut = 1:numel(cutsToShow)
	outlineHandles = fcn_INTERNAL_drawShapeAtCut(demoAxes, cut_distance, vertexSkeleton, cutsToShow(ith_cut), 'none', [0.3 0.55 0.85], 1, []);
	if 1==ith_cut
		set(outlineHandles(end), 'HandleVisibility', 'on', 'DisplayName', 'Eroded by 0.5, 1, 1.5 ... m');
	end
	drawnow;
	pause(0.4);
end
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Step 1: every wall moved inward by 0.5 m, 1 m, 1.5 m, ... (the cut): the shape shrinks and its corners slide inward'}, secondsPerStep);

%% Step 2: the paths of the corners are the vertex skeleton
skeletonHandles = fcn_INTERNAL_drawSkeleton(demoAxes, cut_distance, vertexSkeleton, cut_distance(end), [0.9 0.4 0.1], []);
set(skeletonHandles(1), 'HandleVisibility', 'on', 'DisplayName', 'Vertex skeleton');
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{sprintf('Step 2: join each corner to where it went: these paths are the vertex skeleton (%.0f events, the last at a cut of %.2f m)', ...
	numel(cut_distance)-1, cut_distance(end))}, secondsPerStep);

%% Step 3: the corners move at different speeds
% Each wall moves 1 m per m of cut, but a corner moves along its path at
% 1/sin(half its angle): a sharp corner moves fastest.
startPiece = vertexSkeleton(1).polytope(1);
cornerSpeeds = vecnorm(startPiece.vector_direction_of_unit_cut, 2, 2);
speedHandles = fcn_INTERNAL_labelSpeeds(demoAxes, startPiece.Vertices, startPiece.vector_direction_of_unit_cut);
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Step 3: every wall moves in at 1 m per m of cut, but the corners do not: the numbers are each corner''s speed';
	sprintf('A sharp corner moves faster, at 1/sin(half its angle): here from %.2f to %.2f m per m of cut', min(cornerSpeeds), max(cornerSpeeds))}, ...
	secondsPerStep+1);

%% Step 4: exact, not an approximation
% At a cut of 2 m, each corner of the shrunk shape should be exactly 2 m
% from the nearest original wall. Measure it.
checkCut = 2;
delete(speedHandles);
checkHandles = fcn_INTERNAL_drawShapeAtCut(demoAxes, cut_distance, vertexSkeleton, checkCut, 'none', [0 0.25 0.6], 3, []);
set(checkHandles(end), 'HandleVisibility', 'on', 'DisplayName', 'Cut of 2 m');
checkDepth = find(cut_distance <= checkCut, 1, 'last');
checkPiece = vertexSkeleton(checkDepth).polytope(1);
checkCorners = checkPiece.Vertices + checkPiece.vector_direction_of_unit_cut*(checkCut - cut_distance(checkDepth));
cornerClearances = fcn_INTERNAL_distanceToWalls(checkCorners, shape);
largestError = max(abs(cornerClearances - checkCut));
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{sprintf('Step 4: exact, not an approximation: at a cut of 2 m every corner is 2 m from the nearest wall, to %.1g m (rounding)', largestError);
	'Between events everything moves in straight lines, so each event is solved exactly: no grid, no sampling'}, ...
	secondsPerStep+1);

%% Step 5: each event is a circle that touches three walls
% Where two corners meet, the meeting point is the same distance (the cut)
% from three walls: the wall that vanished and its two neighbours. So a
% circle of radius "cut" there touches all three. Three walls fix such a
% circle (three unknowns: its center x, y and its radius), so each event
% is the solution of three linear equations.
delete(checkHandles);
[eventCenters, eventRadii] = fcn_INTERNAL_eventCircles(cut_distance, vertexSkeleton);
circleHandles = gobjects(0);
for ith_event = 1:size(eventCenters,1)
	circleHandles(end+1) = fcn_INTERNAL_drawCircle(demoAxes, eventCenters(ith_event,:), eventRadii(ith_event), [0.1 0.6 0.3]); %#ok<SAGROW>
	drawnow;
	pause(0.8);
end
set(circleHandles(1), 'HandleVisibility', 'on', 'DisplayName', 'Circle at each event');
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Step 5: at each event two corners meet at a point the same distance from three walls: a circle there touches all three';
	'Three walls fix a circle (x, y, radius: 3 unknowns, 3 equations). The last circle is the largest that fits in the shape'}, ...
	secondsPerStep+1);

%% Step 6: found once, then any cut is quick
% The skeleton is the slow part, done once. The shape at any later cut is
% each corner moved along its path: fcn_VSkel_polytopeShrinkFromEdges_fast
% reuses the skeleton given to it.
% (Each timing uses its own tic handle, so that a timer the user started
% with a bare tic is left alone.)
skeletonTimer = tic;
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(shape, FigNum=-1);
secondsForSkeleton = toc(skeletonTimer);
shapePolytope.vertices = shape;
manyCuts = linspace(0, 0.99*cut_distance(end), 200);
cutsTimer = tic;
for ith_cut = 1:numel(manyCuts)
	shrunkPolytopes = fcn_VSkel_polytopeShrinkFromEdges_fast(shapePolytope, manyCuts(ith_cut), ...
		CutDistance=cut_distance, VertexSkeleton=vertexSkeleton, FigNum=-1);
end
secondsForCuts = toc(cutsTimer);
% Show a quick sweep through those cuts
for ith_cut = 1:10:numel(manyCuts)
	sweepHandles = fcn_INTERNAL_drawShapeAtCut(demoAxes, cut_distance, vertexSkeleton, manyCuts(ith_cut), [0.7 0.82 0.95], [0 0.25 0.6], 2, []);
	drawnow;
	pause(0.1);
	delete(sweepHandles);
end
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{sprintf('Step 6: the skeleton is found once (%.2f s here); then the shape at any cut is just each corner moved along its path', secondsForSkeleton);
	sprintf('200 different cuts took %.3f s in all (%.2f ms each): no new geometry to solve', secondsForCuts, 1000*secondsForCuts/numel(manyCuts))}, ...
	secondsPerStep+1);

%% Step 7: the animation pauses at each event
% fcn_VSkel_animateVertexSkeleton times an animation: steady shrinking,
% a short pause where corners merge, a longer one where the number of
% pieces changes. Here its timing plays in this figure.
fcn_INTERNAL_clearAxes(demoAxes);
plot(demoAxes, shape(:,1), shape(:,2), '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 1, 'HandleVisibility', 'off');
fcn_INTERNAL_playAnimation(demoAxes, goalText, ...
	'Step 7: the animation, with a short pause at each event (corners merge) and a longer one if the pieces change', ...
	cut_distance, vertexSkeleton, 12, []);
pause(1);

%% Summary, then wait for the user
% Leave the whole story in one picture: the shape, its skeleton, the
% corner speeds and the circles at the events.
fcn_INTERNAL_clearAxes(demoAxes);
plot(demoAxes, shape(:,1), shape(:,2), 'k-', 'LineWidth', 2, 'DisplayName', 'The shape');
skeletonHandles = fcn_INTERNAL_drawSkeleton(demoAxes, cut_distance, vertexSkeleton, cut_distance(end), [0.9 0.4 0.1], []);
set(skeletonHandles(1), 'HandleVisibility', 'on', 'DisplayName', 'Vertex skeleton');
circleHandles = gobjects(0);
for ith_event = 1:size(eventCenters,1)
	circleHandles(end+1) = fcn_INTERNAL_drawCircle(demoAxes, eventCenters(ith_event,:), eventRadii(ith_event), [0.1 0.6 0.3]); %#ok<SAGROW>
end
set(circleHandles(1), 'HandleVisibility', 'on', 'DisplayName', 'Circle at each event');
fcn_INTERNAL_labelSpeeds(demoAxes, startPiece.Vertices, startPiece.vector_direction_of_unit_cut);
legend(demoAxes, 'Location', 'eastoutside');
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Summary: the skeleton is the exact path of every corner under erosion; corners move at 1/sin(half their angle);';
	'each event is a circle touching three walls; found once, it gives the shape at any cut. Next: a non-convex shape.';
	'Press any key or click in this figure to end the demo and close the figure.'}, 0);
fcn_INTERNAL_waitForUser(demoFigure);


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

%% fcn_INTERNAL_labelSpeeds
function textHandles = fcn_INTERNAL_labelSpeeds(demoAxes, corners, cornerVelocities)
% Writes each corner's speed (the length of its velocity per unit of cut)
% just outside the corner, opposite to the way it moves
textHandles = gobjects(size(corners,1),1);
for ith_corner = 1:size(corners,1)
	thisSpeed = norm(cornerVelocities(ith_corner,:));
	outward = -cornerVelocities(ith_corner,:)/thisSpeed;
	labelPlace = corners(ith_corner,:) + 0.9*outward;
	textHandles(ith_corner) = text(demoAxes, labelPlace(1), labelPlace(2), sprintf('%.2f', thisSpeed), ...
		'HorizontalAlignment', 'center', 'Color', [0.8 0.3 0], 'FontWeight', 'bold');
end
end % Ends fcn_INTERNAL_labelSpeeds

%% fcn_INTERNAL_distanceToWalls
function clearances = fcn_INTERNAL_distanceToWalls(points, closedLoop)
% The distance from each point to the nearest wall of a convex,
% counter-clockwise closed loop, measured to the wall's line (for a point
% inside a convex shape, the nearest line is the nearest wall)
wallStarts = closedLoop(1:end-1,:);
wallVectors = diff(closedLoop,1,1);
inwardNormals = [-wallVectors(:,2) wallVectors(:,1)]./vecnorm(wallVectors,2,2);
clearances = zeros(size(points,1),1);
for ith_point = 1:size(points,1)
	distancesToLines = sum((points(ith_point,:) - wallStarts).*inwardNormals, 2);
	clearances(ith_point) = min(distancesToLines);
end
end % Ends fcn_INTERNAL_distanceToWalls

%% fcn_INTERNAL_eventCircles
function [eventCenters, eventRadii] = fcn_INTERNAL_eventCircles(cut_distance, vertexSkeleton)
% At each event, the points where two or more corners meet: each is the
% center of a circle whose radius is the cut there
allVertices = vertcat(vertexSkeleton(1).polytope.Vertices);
tolerance = 1E-9*max(max(allVertices,[],1) - min(allVertices,[],1));
eventCenters = zeros(0,2);
eventRadii = zeros(0,1);
for ith_depth = 1:numel(cut_distance)-1
	eventCut = cut_distance(ith_depth+1);
	for ith_piece = 1:numel(vertexSkeleton(ith_depth).polytope)
		thisPiece = vertexSkeleton(ith_depth).polytope(ith_piece);
		movedVertices = thisPiece.Vertices + thisPiece.vector_direction_of_unit_cut*(eventCut - cut_distance(ith_depth));
		flagUsed = false(size(movedVertices,1),1);
		for ith_vertex = 1:size(movedVertices,1)
			if flagUsed(ith_vertex)
				continue
			end
			flagSame = vecnorm(movedVertices - movedVertices(ith_vertex,:), 2, 2) < tolerance;
			if sum(flagSame) > 1
				eventCenters(end+1,:) = mean(movedVertices(flagSame,:),1); %#ok<AGROW>
				eventRadii(end+1,1) = eventCut; %#ok<AGROW>
			end
			flagUsed = flagUsed | flagSame;
		end
	end
end
end % Ends fcn_INTERNAL_eventCircles

%% fcn_INTERNAL_drawCircle
function circleHandle = fcn_INTERNAL_drawCircle(demoAxes, center, radius, lineColor)
% A dashed circle, with a dot at its center
angles = linspace(0, 2*pi, 120)';
circleHandle = plot(demoAxes, center(1) + radius*cos(angles), center(2) + radius*sin(angles), '--', ...
	'Color', lineColor, 'LineWidth', 1.5, 'HandleVisibility', 'off');
plot(demoAxes, center(1), center(2), '.', 'Color', lineColor, 'MarkerSize', 14, 'HandleVisibility', 'off');
end % Ends fcn_INTERNAL_drawCircle

%% fcn_INTERNAL_playAnimation
function fcn_INTERNAL_playAnimation(demoAxes, goalText, stepText, cut_distance, vertexSkeleton, totalSeconds, wallColors)
% Plays the shape shrinking in demoAxes, with the timing of
% fcn_VSkel_animateVertexSkeleton (called with FigNum=-1, it only works out
% the frames' cuts and delays): steady shrinking, a short pause where
% corners merge, a longer pause where the number of pieces changes. The
% title gives the cut and says what happened at the latest event. At the
% end, the whole skeleton is left drawn. wallColors: [] for the usual
% colours, or one colour per input wall (weighted skeletons).
[frameCuts, frameDelays] = fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, ...
	TotalSeconds=totalSeconds, ShortPause=1.2, LongPause=2.5, EndHold=0.5, Nframes=50, FigNum=-1);
eventLines = fcn_INTERNAL_describeEvents(cut_distance, vertexSkeleton);
latestEvent = 'Latest event: none yet';
if isempty(wallColors)
	pathColor = [0.9 0.4 0.1];
	faceColor = [0.7 0.82 0.95];
	cutFormat = 'cut %.2f m'; % the ordinary skeleton: a distance
else
	pathColor = [];
	faceColor = [0.94 0.94 0.94];
	cutFormat = 'time t = %.2f'; % a weighted skeleton: wall i has moved weight(i)*t
end
frameHandles = gobjects(0);
for ith_frame = 1:numel(frameCuts)
	thisCut = frameCuts(ith_frame);
	delete(frameHandles);
	frameHandles = [fcn_INTERNAL_drawSkeleton(demoAxes, cut_distance, vertexSkeleton, thisCut, pathColor, wallColors), ...
		fcn_INTERNAL_drawShapeAtCut(demoAxes, cut_distance, vertexSkeleton, thisCut, faceColor, [0 0.25 0.6], 2, wallColors)];
	eventIndex = find(abs(cut_distance(2:end) - thisCut) <= 1E-9*max(1,abs(thisCut)), 1);
	if ~isempty(eventIndex)
		latestEvent = sprintf(['Event at ' cutFormat ': %s'], thisCut, eventLines{eventIndex});
	end
	nowText = sprintf(cutFormat, thisCut);
	title(demoAxes, {goalText; stepText; sprintf('Now at %s.   %s', nowText, latestEvent)}, 'Interpreter', 'none');
	drawnow;
	pause(frameDelays(ith_frame));
end
delete(frameHandles);
fcn_INTERNAL_drawSkeleton(demoAxes, cut_distance, vertexSkeleton, cut_distance(end), pathColor, wallColors);
end % Ends fcn_INTERNAL_playAnimation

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
function lineHandles = fcn_INTERNAL_drawSkeleton(demoAxes, cut_distance, vertexSkeleton, upToCut, pathColor, wallColors)
% Draws the path of every corner from the start up to the cut upToCut, all
% in pathColor, or, with wallColors (one colour per input wall; the pieces
% need the field wallIndex), each path in the average colour of the walls
% meeting at its corner. Paths of one colour are drawn as one line, with
% NaN gaps, so that even a large skeleton draws quickly.
pathStarts = zeros(0,2);
pathEnds = zeros(0,2);
pathColors = zeros(0,3);
for ith_depth = 1:numel(cut_distance)-1
	if cut_distance(ith_depth) >= upToCut
		break
	end
	stepThisDepth = min(upToCut, cut_distance(ith_depth+1)) - cut_distance(ith_depth);
	for ith_piece = 1:numel(vertexSkeleton(ith_depth).polytope)
		thisPiece = vertexSkeleton(ith_depth).polytope(ith_piece);
		pathStarts = [pathStarts; thisPiece.Vertices]; %#ok<AGROW>
		pathEnds = [pathEnds; thisPiece.Vertices + thisPiece.vector_direction_of_unit_cut*stepThisDepth]; %#ok<AGROW>
		for ith_vertex = 1:size(thisPiece.Vertices,1)
			if isempty(wallColors)
				pathColors(end+1,:) = pathColor; %#ok<AGROW>
			else
				wallsHere = unique(thisPiece.wallIndex(any(thisPiece.Faces==ith_vertex,2)));
				if isempty(wallsHere)
					pathColors(end+1,:) = [0.3 0.3 0.3]; %#ok<AGROW>
				else
					pathColors(end+1,:) = mean(wallColors(wallsHere,:),1); %#ok<AGROW>
				end
			end
		end
	end
end
lineHandles = gobjects(1,0);
[uniqueColors, ~, colorOfPath] = unique(round(pathColors,3), 'rows');
for ith_color = 1:size(uniqueColors,1)
	flagThisColor = colorOfPath==ith_color;
	xValues = [pathStarts(flagThisColor,1) pathEnds(flagThisColor,1) nan(sum(flagThisColor),1)]';
	yValues = [pathStarts(flagThisColor,2) pathEnds(flagThisColor,2) nan(sum(flagThisColor),1)]';
	lineHandles(end+1) = plot(demoAxes, xValues(:), yValues(:), '-', 'Color', uniqueColors(ith_color,:), ...
		'LineWidth', 1.5, 'HandleVisibility', 'off'); %#ok<AGROW>
end
end % Ends fcn_INTERNAL_drawSkeleton

%% fcn_INTERNAL_drawShapeAtCut
function lineHandles = fcn_INTERNAL_drawShapeAtCut(demoAxes, cut_distance, vertexSkeleton, thisCut, faceColor, edgeColor, lineWidth, wallColors)
% Draws every piece of the shape at the cut thisCut: pieces with area are
% filled with faceColor ('none' for outlines only), holes left open; line
% segments and finished points are drawn as lines and dots. With
% wallColors (one colour per input wall; the pieces need the field
% wallIndex), each edge is drawn in its wall's colour. Returns the
% handles of everything drawn (the last one is an outline).
thisDepth = find(cut_distance <= thisCut + 1E-12, 1, 'last');
lineHandles = gobjects(1,0);
for ith_piece = 1:numel(vertexSkeleton(thisDepth).polytope)
	thisPiece = vertexSkeleton(thisDepth).polytope(ith_piece);
	movedVertices = thisPiece.Vertices + thisPiece.vector_direction_of_unit_cut*(thisCut - cut_distance(thisDepth));
	if isempty(thisPiece.Faces)
		lineHandles(end+1) = plot(demoAxes, movedVertices(:,1), movedVertices(:,2), '.', 'Color', edgeColor, ...
			'MarkerSize', 6*lineWidth, 'HandleVisibility', 'off'); %#ok<AGROW>
		continue
	end
	pieceLoops = fcn_VSkel_polytopeLoopsFromFaces(movedVertices, thisPiece.Faces, FigNum=-1);
	flagHasArea = cellfun(@(oneLoop) size(oneLoop,1) > 3, pieceLoops);
	if any(flagHasArea) && ~strcmp(faceColor, 'none')
		lineHandles(end+1) = fcn_INTERNAL_fillLoops(demoAxes, pieceLoops(flagHasArea), faceColor); %#ok<AGROW>
	end
	if isempty(wallColors)
		for ith_loop = 1:numel(pieceLoops)
			lineHandles(end+1) = plot(demoAxes, pieceLoops{ith_loop}(:,1), pieceLoops{ith_loop}(:,2), '-', ...
				'Color', edgeColor, 'LineWidth', lineWidth, 'HandleVisibility', 'off'); %#ok<AGROW>
		end
	else
		for ith_face = 1:size(thisPiece.Faces,1)
			faceEnds = movedVertices(thisPiece.Faces(ith_face,:),:);
			lineHandles(end+1) = plot(demoAxes, faceEnds(:,1), faceEnds(:,2), '-', ...
				'Color', wallColors(thisPiece.wallIndex(ith_face),:), 'LineWidth', 1.5*lineWidth, 'HandleVisibility', 'off'); %#ok<AGROW>
		end
	end
end
end % Ends fcn_INTERNAL_drawShapeAtCut

%% fcn_INTERNAL_fillLoops
function fillHandle = fcn_INTERNAL_fillLoops(demoAxes, loopsWithArea, faceColor)
% Fills one piece: its counter-clockwise loops (outer) minus its clockwise
% loops (holes), using polyshape, with no edge lines. polyshape warns when
% it tidies a loop (for example, two vertices at one place where a hole
% has joined the outline); that is expected here, so the warning is off
% while it works.
warningState = warning('off', 'MATLAB:polyshape:repairedBySimplify');
outerShape = polyshape();
holeShape = polyshape();
for ith_loop = 1:numel(loopsWithArea)
	openLoop = loopsWithArea{ith_loop}(1:end-1,:);
	signedArea = 0.5*sum(openLoop(:,1).*openLoop([2:end 1],2) - openLoop([2:end 1],1).*openLoop(:,2));
	if signedArea > 0
		outerShape = union(outerShape, polyshape(openLoop));
	else
		holeShape = union(holeShape, polyshape(openLoop));
	end
end
warning(warningState);
fillHandle = plot(demoAxes, subtract(outerShape, holeShape), 'FaceColor', faceColor, 'FaceAlpha', 1, ...
	'EdgeColor', 'none', 'HandleVisibility', 'off');
end % Ends fcn_INTERNAL_fillLoops

%% fcn_INTERNAL_clearAxes
function fcn_INTERNAL_clearAxes(demoAxes)
% Clears the axes, including lines whose handles are hidden (cla alone
% would leave them) and the legend
delete(allchild(demoAxes));
legend(demoAxes, 'off');
end % Ends fcn_INTERNAL_clearAxes

%% fcn_INTERNAL_openDemoFigure
function demoFigure = fcn_INTERNAL_openDemoFigure(figureTag, figureName)
% One figure per demo: reuse this demo's figure if it is still open
demoFigure = findobj(groot, 'Type', 'figure', 'Tag', figureTag);
if isempty(demoFigure)
	demoFigure = figure('Tag', figureTag);
else
	demoFigure = demoFigure(1);
	clf(demoFigure);
	if strcmp(demoFigure.Visible, 'on')
		figure(demoFigure); % bring it to the front
	end
end
set(demoFigure, 'Name', figureName, 'NumberTitle', 'off');
end % Ends fcn_INTERNAL_openDemoFigure

%% fcn_INTERNAL_narrate
function fcn_INTERNAL_narrate(demoAxes, goalText, stepLines, secondsToShow)
% The title narrates: the goal on top, then this step's lines. Then a
% pause, so the step can be read before the next one changes the figure.
title(demoAxes, [{goalText}; stepLines(:)], 'Interpreter', 'none');
drawnow;
pause(secondsToShow);
end % Ends fcn_INTERNAL_narrate

%% fcn_INTERNAL_waitForUser
function fcn_INTERNAL_waitForUser(demoFigure)
% Keeps the result on screen until a key press in the figure, a click, or
% the figure is closed; a key press or click then closes the figure, so
% the demo ends cleanly. With no one to press a key (matlab -batch, or a
% hidden figure), waits 5 s instead and leaves the figure open, so a test
% can check it.
if batchStartupOptionUsed || strcmp(demoFigure.Visible, 'off')
	pause(5);
	return
end
set(groot, 'CurrentFigure', demoFigure); % waitforbuttonpress watches this figure
try
	waitforbuttonpress;
catch
	% The figure was closed: that also ends the demo
end
if ishghandle(demoFigure)
	close(demoFigure); % a key press or click ends the demo and closes its figure
end
end % Ends fcn_INTERNAL_waitForUser
