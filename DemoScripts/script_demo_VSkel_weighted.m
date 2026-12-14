%% script_demo_VSkel_weighted
% Demo: the weighted vertex skeleton. So far every wall moved inward at
% the same speed. With fcn_VSkel_polytopeFindWeightedSkeleton each wall
% gets its own speed, its weight: after a "time" t, wall i has moved in by
% weight(i)*t. A wall to keep away from (a drop-off, a hot oven, a busy
% aisle) gets a larger weight, so the shrunk shape, and its middle line,
% keep further from it. Walls and paths are coloured by weight, light blue
% (low) to dark blue (high), as fcn_VSkel_animateVertexSkeleton does with
% its Weights option.
%
% How to run: first run script_demo_VSkel from the repo root (it puts
% this repo's folders on the path), then either choose this demo from its
% menu, or type:
%       script_demo_VSkel_weighted
%
% It shows its work in one figure, whose title narrates each step; it
% prints nothing to the Command Window. The last step waits for a key
% press or click in the figure, or for the figure to be closed.
% Explanation: Documents/Documentation_VSkel_DemoExplanation_weighted.md
%
% This script was written on 2026_12_14 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v1.0 (2026-12-06)

% REVISION HISTORY:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - wrote the demo (VertexSkeleton W019, item 6 of Sean's list)

% TO-DO:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 3.5; % at least 2 s per step, so each step can be read
weightRange = [1 3];  % the weights used below run from 1 to 3; colours span this range

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VSkel_polytopeFindWeightedSkeleton','file')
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
goalText = sprintf('%s: the weighted skeleton: walls that move inward at different speeds', demoLabel);

demoFigure = fcn_INTERNAL_openDemoFigure('script_demo_VSkel_weighted', goalText);
demoAxes = axes(demoFigure);
hold(demoAxes,'on');
axis(demoAxes,'equal');
grid(demoAxes,'on');
xlabel(demoAxes,'x (m)');
ylabel(demoAxes,'y (m)');
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Goal: keep the shrunk shape, and its middle line, further from walls that are dangerous, by giving them a larger weight'}, ...
	secondsPerStep);

%% Setup: a rectangle with all weights 1
% With every weight 1, the weighted skeleton is the ordinary one
rectangle = [0 0; 10 0; 10 5; 0 5; 0 0];   % edge 1 is the bottom wall
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton(rectangle, Weights=[1 1 1 1]);
plot(demoAxes, rectangle(:,1), rectangle(:,2), 'k-', 'LineWidth', 2, 'DisplayName', 'The shape');
skeletonHandles = fcn_INTERNAL_drawSkeleton(demoAxes, cut_distance, vertexSkeleton, cut_distance(end), [0.9 0.4 0.1], []);
set(skeletonHandles(1), 'HandleVisibility', 'on', 'DisplayName', 'Skeleton, all weights 1');
axis(demoAxes, [-1 11 -1 6]);
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal');
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Setup: a 10 x 5 m rectangle, every wall with weight 1: the ordinary skeleton, its middle line at y = 2.5 m';
	'With weights, the "cut" becomes a time t: after time t, a wall of weight w has moved in by w*t'}, ...
	secondsPerStep+1);

%% Step 1: the bottom wall gets weight 3
% Edge 1 (the bottom wall) moves in three times as fast as the others
rectangleWeights = [3 1 1 1];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton(rectangle, Weights=rectangleWeights);
wallColors = fcn_INTERNAL_wallColors(rectangleWeights, weightRange);
fcn_INTERNAL_clearAxes(demoAxes);
fcn_INTERNAL_addColorBar(demoAxes, weightRange);
fcn_INTERNAL_drawShapeAtCut(demoAxes, cut_distance, vertexSkeleton, 0, 'none', [0 0 0], 1, wallColors);
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Step 1: the bottom wall (dark blue) gets weight 3: it moves in 3 m for every 1 m of the other walls';
	'Each corner now moves in the direction that keeps it on both of its moving walls'}, ...
	secondsPerStep);
fcn_INTERNAL_playAnimation(demoAxes, goalText, 'Step 1: shrinking with the bottom wall at weight 3', ...
	cut_distance, vertexSkeleton, 10, wallColors);
lineHeight = fcn_INTERNAL_heightOfFirstLine(cut_distance, vertexSkeleton);
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{sprintf('Step 1: the rectangle squeezed to a line at t = %.2f, at height %.2f m (2.5 m with all weights 1):', cut_distance(2), lineHeight);
	sprintf('%.2f m from the weight-3 wall and %.2f m from the top: three times as far from the dangerous wall', lineHeight, 5-lineHeight)}, ...
	secondsPerStep+1);

%% Step 2: two rooms whose corridor has one weighted wall
% The library's 'two rooms' test shape: two 4 x 4 rooms joined by a
% corridor 1 m wide. Edge 3 is the corridor's bottom wall.
twoRoomsLoops = fcn_VSkel_loadTestShape('two rooms');
twoRooms = twoRoomsLoops{1};
twoRoomsWeights = ones(size(twoRooms,1)-1,1);
twoRoomsWeights(3) = 3;
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton(twoRooms, Weights=twoRoomsWeights);
wallColors = fcn_INTERNAL_wallColors(twoRoomsWeights, weightRange);
fcn_INTERNAL_clearAxes(demoAxes);
fcn_INTERNAL_drawShapeAtCut(demoAxes, cut_distance, vertexSkeleton, 0, 'none', [0 0 0], 1, wallColors);
axis(demoAxes, [-1 13 -1 5]);
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Step 2: two 4 x 4 m rooms joined by a corridor 1 m wide; the corridor''s bottom wall gets weight 3'}, secondsPerStep);
fcn_INTERNAL_playAnimation(demoAxes, goalText, 'Step 2: shrinking with the corridor''s bottom wall at weight 3', ...
	cut_distance, vertexSkeleton, 10, wallColors);
lineHeight = fcn_INTERNAL_heightOfFirstLine(cut_distance, vertexSkeleton);
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{sprintf('Step 2: the corridor closed at t = %.2f (0.5 with all weights 1), on a line at y = %.2f m (2.00 with all weights 1):', cut_distance(2), lineHeight);
	'a robot following the middle line keeps 3 times as far from the weighted wall as from the other'}, ...
	secondsPerStep+1);

%% Step 3: a floor plan with three levels of weight
% The library's 'showcase floor plan': the corridor's bottom wall (edge 3)
% gets weight 3; the room's left wall (edge 22) and the wing's right wall
% (edge 11) get weight 2; the rest keep weight 1
floorLoops = fcn_VSkel_loadTestShape('showcase floor plan');
floorPlan = floorLoops{1};
floorWeights = ones(size(floorPlan,1)-1,1);
floorWeights(3) = 3;
floorWeights([11 22]) = 2;
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton(floorPlan, Weights=floorWeights);
wallColors = fcn_INTERNAL_wallColors(floorWeights, weightRange);
fcn_INTERNAL_clearAxes(demoAxes);
fcn_INTERNAL_drawShapeAtCut(demoAxes, cut_distance, vertexSkeleton, 0, 'none', [0 0 0], 1, wallColors);
axis(demoAxes, [-1 21 -1 15]);
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Step 3: a floor plan; the corridor''s bottom wall has weight 3, the room''s left wall and the wing''s right wall weight 2'}, ...
	secondsPerStep);
fcn_INTERNAL_playAnimation(demoAxes, goalText, 'Step 3: shrinking with three levels of weight', ...
	cut_distance, vertexSkeleton, 14, wallColors);
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{sprintf('Step 3: %.0f events, the last at t = %.2f. Each edge keeps its wall''s colour through every split,', numel(cut_distance)-1, cut_distance(end));
	'and each path takes the colour of the walls that move its corner: the skeleton bends away from the heavy walls'}, ...
	secondsPerStep+1);

%% Step 4: what is not supported yet
% Holes are not supported yet by the weighted skeleton: it says so with an
% error, rather than give a wrong answer
ringLoops = fcn_VSkel_loadTestShape('ring');
try
	fcn_VSkel_polytopeFindWeightedSkeleton(ringLoops);
	errorText = 'no error (not expected)';
catch weightedError
	errorText = weightedError.identifier;
end
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{sprintf('Step 4: not supported yet, each with a clear error: holes (%s), and two walls of different', errorText);
	'weights that come to lie on one straight line (VSkel:weightedParallelWalls), where the weighted skeleton is not defined'}, ...
	secondsPerStep+1);

%% Summary, then wait for the user
% The three weighted shapes side by side, each with its whole skeleton
fcn_INTERNAL_clearAxes(demoAxes);
summaryShapes = {rectangle, twoRooms, floorPlan};
summaryWeights = {rectangleWeights(:), twoRoomsWeights, floorWeights};
summaryOffsets = [0 4; 12 4.5; 26 0];
for ith_shape = 1:numel(summaryShapes)
	shiftedShape = summaryShapes{ith_shape} + summaryOffsets(ith_shape,:);
	[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton(shiftedShape, Weights=summaryWeights{ith_shape}, FigNum=-1);
	wallColors = fcn_INTERNAL_wallColors(summaryWeights{ith_shape}, weightRange);
	fcn_INTERNAL_drawSkeleton(demoAxes, cut_distance, vertexSkeleton, cut_distance(end), [], wallColors);
	fcn_INTERNAL_drawShapeAtCut(demoAxes, cut_distance, vertexSkeleton, 0, 'none', [0 0 0], 1.5, wallColors);
end
axis(demoAxes, [-1 47 -1 15]);
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Summary: a wall''s weight is its inward speed; heavier walls push the shrunk shape and its middle line away.';
	'The same output form as the ordinary skeleton, so plotting, animation and pruning work unchanged. That is all six demos.';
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

%% fcn_INTERNAL_wallColors
function wallColors = fcn_INTERNAL_wallColors(weights, weightRange)
% One colour per wall: each weight is placed on the range weightRange
% (0 at its low end, 1 at its high end) and given the colour there, a
% straight blend through light, middle and dark blue (the 'blues' colours
% of fcn_VSkel_animateVertexSkeleton)
colorStops = [0.62 0.79 0.88; 0.26 0.57 0.78; 0.03 0.19 0.42];
scaledWeights = min(max((weights(:) - weightRange(1))/(weightRange(2) - weightRange(1)), 0), 1);
wallColors = interp1([0; 0.5; 1], colorStops, scaledWeights);
end % Ends fcn_INTERNAL_wallColors

%% fcn_INTERNAL_addColorBar
function fcn_INTERNAL_addColorBar(demoAxes, weightRange)
% A colour bar from the lowest to the highest weight, in the same colours
% as fcn_INTERNAL_wallColors
colormap(demoAxes, fcn_INTERNAL_wallColors(linspace(weightRange(1), weightRange(2), 256)', weightRange));
set(demoAxes, 'CLim', weightRange);
colorbarHandle = colorbar(demoAxes, 'eastoutside');
colorbarHandle.Label.String = 'Wall weight (inward speed)';
end % Ends fcn_INTERNAL_addColorBar

%% fcn_INTERNAL_heightOfFirstLine
function lineHeight = fcn_INTERNAL_heightOfFirstLine(cut_distance, vertexSkeleton)
% The height (y) of the first line segment the shape is squeezed to: the
% middle of the 2-vertex pieces at the first depth that has one
lineHeight = NaN;
for ith_depth = 2:numel(cut_distance)
	allPieces = vertexSkeleton(ith_depth).polytope;
	flagLine = arrayfun(@(onePiece) 2==size(onePiece.Vertices,1) && ~isempty(onePiece.Faces), allPieces);
	if any(flagLine)
		lineVertices = vertcat(allPieces(flagLine).Vertices);
		lineHeight = mean(lineVertices(:,2));
		return
	end
end
end % Ends fcn_INTERNAL_heightOfFirstLine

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
