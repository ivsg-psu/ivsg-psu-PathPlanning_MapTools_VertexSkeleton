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
%
% It shows its work in one figure, whose title narrates each step; it
% prints nothing to the Command Window. The last step waits for a key
% press or click in the figure, or for the figure to be closed.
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
goalText = sprintf('%s: shapes with holes: holes grow, join the walls, and split the shape', demoLabel);

demoFigure = fcn_INTERNAL_openDemoFigure('script_demo_VSkel_holes', goalText);
demoAxes = axes(demoFigure);
hold(demoAxes,'on');
axis(demoAxes,'equal');
grid(demoAxes,'on');
xlabel(demoAxes,'x (m)');
ylabel(demoAxes,'y (m)');
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Goal: see how holes change the skeleton: a hole''s walls move into the material, so the hole grows'}, secondsPerStep);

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
	'Step 1: a convex outline (10 x 5) with a convex hole (2 x 3, blue); the arrows show each loop''s direction';
	'Step 2: a convex outline (12 x 8) with a NON-convex, L-shaped hole';
	'Step 3: a NON-convex outline (an L, arms 4 m wide) with a small hole near its corner'};
afterLines = {
	{'Step 1: the hole grew until it met the top and bottom walls at once (cut 0.5 m): the hole JOINED the outline';
	'and the ring SPLIT into two rooms; the thin strips above and below the hole were left as lines'};
	{'Step 2: the L-shaped hole grew; its inward corner moved fastest. The hole met the bottom and top walls at 1 m,';
	'cutting the shape into pieces, each then shrinking on its own as a shape without holes'};
	{'Step 3: the hole joined the bottom wall first (cut 0.5 m), then its corner met the L''s inward corner:';
	'joins and splits happen in any order, and each piece goes on shrinking on its own'}};
for ith_shape = 1:numel(allShapes)
	shapeLoops = allShapes{ith_shape};
	fcn_INTERNAL_clearAxes(demoAxes);
	fcn_INTERNAL_drawLoops(demoAxes, shapeLoops, true);
	allPoints = vertcat(shapeLoops{:});
	axis(demoAxes, [min(allPoints(:,1))-1 max(allPoints(:,1))+1 min(allPoints(:,2))-1 max(allPoints(:,2))+1]);
	legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal');
	fcn_INTERNAL_narrate(demoAxes, goalText, ...
		{setupLines{ith_shape}; 'The outline runs counter-clockwise and the hole clockwise: the material is always on the left of the arrows'}, ...
		secondsPerStep+1);

	% The skeleton, then the shape shrinking: the animation pauses at each
	% event, longer where the number of pieces changes
	[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(shapeLoops);
	fcn_INTERNAL_clearAxes(demoAxes);
	fcn_INTERNAL_drawLoops(demoAxes, shapeLoops, false);
	fcn_INTERNAL_playAnimation(demoAxes, goalText, ...
		sprintf('Step %.0f: shrinking; the hole grows as the outline moves in', ith_shape), ...
		cut_distance, vertexSkeleton, 12, []);
	fcn_INTERNAL_narrate(demoAxes, goalText, afterLines{ith_shape}, secondsPerStep+1);
end

%% Summary, then wait for the user
% All three shapes side by side, each with its whole skeleton
fcn_INTERNAL_clearAxes(demoAxes);
shapeOffsets = [0 2.5; 12 0; 26 -1];
for ith_shape = 1:numel(allShapes)
	shiftedLoops = cellfun(@(oneLoop) oneLoop + shapeOffsets(ith_shape,:), allShapes{ith_shape}, 'UniformOutput', false);
	[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(shiftedLoops, FigNum=-1);
	loopHandles = fcn_INTERNAL_drawLoops(demoAxes, shiftedLoops, false);
	skeletonHandles = fcn_INTERNAL_drawSkeleton(demoAxes, cut_distance, vertexSkeleton, cut_distance(end), [0.9 0.4 0.1], []);
	if 1==ith_shape
		set(skeletonHandles(1), 'HandleVisibility', 'on', 'DisplayName', 'Vertex skeleton');
	else
		set(loopHandles, 'HandleVisibility', 'off');
	end
end
axis(demoAxes, [-1 37 -2 10]);
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal');
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Summary: a hole is a clockwise loop; it grows, JOINS the outline (or another hole) where it reaches it,';
	'and SPLITS the shape where it reaches walls on both sides. Next: what to do when holes are drawn wrongly.';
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

%% fcn_INTERNAL_drawLoops
function loopHandles = fcn_INTERNAL_drawLoops(demoAxes, shapeLoops, flagArrows)
% Draws the outline in black and the holes filled blue (a hole is a loop
% after the first that runs clockwise), with one legend entry for each. With
% flagArrows, an arrow at the middle of each edge shows the loop's
% direction.
loopHandles = gobjects(1,numel(shapeLoops));
flagHoleShown = false;
for ith_loop = 1:numel(shapeLoops)
	thisLoop = shapeLoops{ith_loop};
	signedArea = 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
	if ith_loop > 1 && signedArea < 0
		% Holes are filled blue, a colour far from the orange skeleton
		% (Sean, Q039 A)
		loopColor = [0 0.45 0.74];
		loopHandles(ith_loop) = fill(demoAxes, thisLoop(:,1), thisLoop(:,2), loopColor, 'FaceAlpha', 0.35, ...
			'EdgeColor', loopColor, 'LineWidth', 2, 'DisplayName', 'Hole (clockwise)');
		if flagHoleShown
			set(loopHandles(ith_loop), 'HandleVisibility', 'off');
		end
		flagHoleShown = true;
	else
		loopColor = [0 0 0];
		loopHandles(ith_loop) = plot(demoAxes, thisLoop(:,1), thisLoop(:,2), '-', 'Color', loopColor, 'LineWidth', 2, 'DisplayName', 'Outline (counter-clockwise)');
		if ith_loop > 1
			set(loopHandles(ith_loop), 'HandleVisibility', 'off');
		end
	end
	if flagArrows
		edgeMiddles = (thisLoop(1:end-1,:) + thisLoop(2:end,:))/2;
		edgeDirections = diff(thisLoop,1,1)./vecnorm(diff(thisLoop,1,1),2,2);
		quiver(demoAxes, edgeMiddles(:,1) - 0.3*edgeDirections(:,1), edgeMiddles(:,2) - 0.3*edgeDirections(:,2), ...
			0.6*edgeDirections(:,1), 0.6*edgeDirections(:,2), 0, 'Color', loopColor, 'LineWidth', 1.5, ...
			'MaxHeadSize', 2, 'HandleVisibility', 'off');
	end
end
end % Ends fcn_INTERNAL_drawLoops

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
