%% script_demo_VSkel_nonconvex
% Demo: the vertex skeleton of non-convex shapes. An inward-pointing
% (reflex) corner moves faster than the walls and can hit a wall on the
% far side, splitting the shape; two inward corners can meet each other;
% and where two parallel walls meet, the part between them becomes a line
% segment that shrinks from both ends. Each shape's events are compared
% with the cuts worked out by hand in fcn_VSkel_loadTestShape.
%
% How to run: first run script_demo_VSkel from the repo root (it puts
% this repo's folders on the path), then either choose this demo from its
% menu, or type:
%       script_demo_VSkel_nonconvex
%
% It shows its work in one figure, whose title narrates each step; it
% prints nothing to the Command Window. The last step waits for a key
% press or click in the figure, or for the figure to be closed.
% Explanation: Documents/Documentation_VSkel_DemoExplanation_nonconvex.md
%
% This script was written on 2026_12_14 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v1.0 (2026-12-06)

% REVISION HISTORY:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - wrote the demo (VertexSkeleton W019, item 2 of Sean's list)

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
goalText = sprintf('%s: non-convex shapes: inward corners, splits, and parts that become lines', demoLabel);

demoFigure = fcn_INTERNAL_openDemoFigure('script_demo_VSkel_nonconvex', goalText);
demoAxes = axes(demoFigure);
hold(demoAxes,'on');
axis(demoAxes,'equal');
grid(demoAxes,'on');
xlabel(demoAxes,'x (m)');
ylabel(demoAxes,'y (m)');
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Goal: see what changes when a shape has inward-pointing corners: the shape can split into pieces'}, secondsPerStep);

%% The three shapes, each made to show one kind of event
% Each is one of the library's test shapes, with its events worked out by
% hand (see fcn_VSkel_loadTestShape('list') for all of them)
shapeNames = {'tip lands on a wall', 'two tips that meet', 'L, unequal widths'};
setupLines = {
	'Step 1: a 10 x 4 room with a V-shaped notch from below; its tip (red) is an inward corner';
	'Step 2: a 10 x 10 room with a notch from below and one from above; their tips (red) point at each other';
	'Step 3: an L whose arms are 1 m and 2 m wide: each arm is a pair of parallel walls'};
afterLines = {
	{'Step 1: the tip moved up 3.16 times faster than the top wall came down, and landed on it: a SPLIT into two pieces';
	'Each piece then squeezed to a line where its top and bottom walls met, and each line shrank to a point'};
	{'Step 2: the two tips met each other, vertex on vertex, and split the room into two mirror halves';
	'Each half lost its top and bottom walls and ended as a triangle shrinking to a point'};
	{'Step 3: the thin arm''s parallel walls met first (cut 0.5 m): that arm became a LINE SEGMENT and broke off';
	'A line shrinks from both ends at 1 m per m of cut. The wide arm closed at 1 m; the last line ended at 2.5 m'}};
for ith_shape = 1:numel(shapeNames)
	% Show the shape, with its inward corners marked and labelled with
	% their speeds
	[shapeLoops, shapeInfo] = fcn_VSkel_loadTestShape(shapeNames{ith_shape});
	shape = shapeLoops{1};
	fcn_INTERNAL_clearAxes(demoAxes);
	plot(demoAxes, shape(:,1), shape(:,2), 'k-', 'LineWidth', 2, 'DisplayName', 'The shape');
	axis(demoAxes, [min(shape(:,1))-1.5 max(shape(:,1))+1.5 min(shape(:,2))-1.5 max(shape(:,2))+1.5]);
	[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(shape);
	startPiece = vertexSkeleton(1).polytope(1);
	flagInward = fcn_INTERNAL_findInwardCorners(startPiece.Vertices, startPiece.Faces);
	if any(flagInward)
		plot(demoAxes, startPiece.Vertices(flagInward,1), startPiece.Vertices(flagInward,2), 'o', ...
			'Color', [0.8 0.1 0.1], 'MarkerSize', 10, 'LineWidth', 2, 'DisplayName', 'Inward corner');
		fcn_INTERNAL_labelSpeeds(demoAxes, startPiece.Vertices(flagInward,:), startPiece.vector_direction_of_unit_cut(flagInward,:));
	end
	legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal');
	if any(flagInward)
		speedLine = sprintf('An inward corner moves faster than any wall: here %.2f m per m of cut (the number by it); the walls move at 1', ...
			max(vecnorm(startPiece.vector_direction_of_unit_cut(flagInward,:),2,2)));
	else
		speedLine = 'All corners point outward here except the one where the arms meet';
	end
	fcn_INTERNAL_narrate(demoAxes, goalText, {setupLines{ith_shape}; speedLine}, secondsPerStep+1);

	% Play it shrinking: the animation pauses at each event
	fcn_INTERNAL_playAnimation(demoAxes, goalText, ...
		sprintf('Step %.0f: shrinking; the animation pauses longer where the number of pieces changes', ith_shape), ...
		cut_distance, vertexSkeleton, 10, []);

	% What happened, and the check against the cuts worked out by hand
	if ~isempty(shapeInfo.ExpectedCuts)
		handCuts = shapeInfo.ExpectedCuts;
		checkLine = sprintf('Events at cuts %s m; worked out by hand: %s m (largest difference %.1g m)', ...
			mat2str(cut_distance',4), mat2str(handCuts',4), max(abs(cut_distance - handCuts)));
	else
		checkLine = sprintf('Events at cuts %s m; the first, worked out by hand: %.4g m (difference %.1g m)', ...
			mat2str(cut_distance',4), shapeInfo.ExpectedFirstCut, abs(cut_distance(2) - shapeInfo.ExpectedFirstCut));
	end
	fcn_INTERNAL_narrate(demoAxes, goalText, [afterLines{ith_shape}; {checkLine}], secondsPerStep+2);
end

%% Summary, then wait for the user
% All three shapes side by side, each with its whole skeleton
fcn_INTERNAL_clearAxes(demoAxes);
shapeOffsets = [0 3; 12 0; 24 2.5];
for ith_shape = 1:numel(shapeNames)
	shapeLoops = fcn_VSkel_loadTestShape(shapeNames{ith_shape});
	shape = shapeLoops{1} + shapeOffsets(ith_shape,:);
	[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(shape, FigNum=-1);
	outlineHandle = plot(demoAxes, shape(:,1), shape(:,2), 'k-', 'LineWidth', 2, 'DisplayName', 'The shapes');
	skeletonHandles = fcn_INTERNAL_drawSkeleton(demoAxes, cut_distance, vertexSkeleton, cut_distance(end), [0.9 0.4 0.1], []);
	if 1==ith_shape
		set(skeletonHandles(1), 'HandleVisibility', 'on', 'DisplayName', 'Vertex skeleton');
	else
		set(outlineHandle, 'HandleVisibility', 'off');
	end
end
axis(demoAxes, [-1 31 -1 11]);
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal');
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Summary: an inward corner can hit a wall (split) or another inward corner (they meet); parallel walls leave a line.';
	'The skeleton is still exact: the events matched the cuts worked out by hand. Next: shapes with holes.';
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

%% fcn_INTERNAL_findInwardCorners
function flagInward = fcn_INTERNAL_findInwardCorners(vertices, faces)
% True for each corner that points inward (a reflex corner): turning from
% the edge that arrives at it to the edge that leaves it is a right turn
% (the inside is on the left of every edge)
flagInward = false(size(vertices,1),1);
for ith_vertex = 1:size(vertices,1)
	arriving = faces(faces(:,2)==ith_vertex,:);
	leaving = faces(faces(:,1)==ith_vertex,:);
	if isempty(arriving) || isempty(leaving)
		continue
	end
	inVector = vertices(ith_vertex,:) - vertices(arriving(1,1),:);
	outVector = vertices(leaving(1,2),:) - vertices(ith_vertex,:);
	flagInward(ith_vertex) = (inVector(1)*outVector(2) - inVector(2)*outVector(1)) < 0;
end
end % Ends fcn_INTERNAL_findInwardCorners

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
