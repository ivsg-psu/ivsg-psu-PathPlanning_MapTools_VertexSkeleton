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
% To open it at a given panel (an explanation file names panels), set
% demoStartPanel first, for example:
%       demoStartPanel = 3; script_demo_VSkel_nonconvex
%
% It shows its work in one figure of panels, with buttons along the bottom
% to go back and forward, and to play slower or faster
% (fcn_VSkel_demoPanels); the text at the top narrates each panel and gives
% "Panel 3 of 11, step 7 of 52". It prints nothing to the Command Window.
% It plays by itself, then waits until the figure is closed. Colours: the
% original shape is light gray, the shape at the present cut blue, the
% skeleton orange; white is everything that is not the shape.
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
% - rebuilt on fcn_VSkel_demoPanels in the style of the demo 3 pilot
%   % (W021, W024, D026, D027): panels with back and forward buttons, the
%   % original shape light gray, collapsed pieces as thick as the walls
%   % that made them, shorter pauses

% TO-DO:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
% The reader can pause, step back or slow down at any time, so the pauses
% are short (Sean, D027)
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
goalText = sprintf('%s: non-convex shapes: inward corners, splits, and parts that become lines', demoLabel);

%% The three shapes, each made to show one kind of event
% Each is one of the library's test shapes, with its events worked out by
% hand (see fcn_VSkel_loadTestShape('list') for all of them)
shapeNames = {'tip lands on a wall', 'two tips that meet', 'L, unequal widths'};
setupLines = {
	'Step 1: a 10 x 4 room with a V-shaped notch from below; its tip (red circle) is an inward corner';
	'Step 2: a 10 x 10 room with a notch from below and one from above; their tips (red circles) point at each other';
	'Step 3: an L whose arms are 1 m and 2 m wide: each arm is a pair of parallel walls'};
afterLines = {
	{'Step 1: the tip moved up 3.16 times faster than the top wall came down, and landed on it: a SPLIT into two pieces';
	'Each piece then squeezed to a line where its top and bottom walls met, and each line shrank to a point'};
	{'Step 2: the two tips met each other, vertex on vertex, and split the room into two mirror halves';
	'Each half lost its top and bottom walls and ended as a triangle shrinking to a point'};
	{'Step 3: the thin arm''s parallel walls met first (cut 0.5 m): that arm became a LINE SEGMENT and broke off';
	'A line shrinks from both ends at 1 m per m of cut. The wide arm closed at 1 m; the last line ended at 2.5 m'}};

%% The skeletons, the checks, and the timing of each animation
% Each skeleton is found once; every panel below draws from it. The
% animation's timing comes from fcn_VSkel_animateVertexSkeleton (FigNum=-1
% gives only the frame cuts and delays). The events are checked against
% the cuts worked out by hand.
shapeData = struct('Loops', {}, 'Cuts', {}, 'Skeleton', {}, 'FrameCuts', {}, 'FrameDelays', {}, 'EventLines', {}, ...
	'InwardCorners', {}, 'InwardVelocities', {}, 'SpeedLine', {}, 'CheckLine', {});
for ith_shape = 1:numel(shapeNames)
	[shapeLoops, shapeInfo] = fcn_VSkel_loadTestShape(shapeNames{ith_shape});
	% A demo runs in the base workspace, where another demo may have left
	% a variable of the same name: start each structure fresh
	thisShape = struct();
	thisShape.Loops = shapeLoops;
	[thisShape.Cuts, thisShape.Skeleton] = fcn_VSkel_polytopeFindVertexSkeleton(shapeLoops{1}, FigNum=-1);
	[thisShape.FrameCuts, thisShape.FrameDelays] = fcn_VSkel_animateVertexSkeleton(thisShape.Cuts, thisShape.Skeleton, ...
		TotalSeconds=secondsPerAnimation, ShortPause=0.8, LongPause=1.7, EndHold=0.3, Nframes=50, FigNum=-1);
	thisShape.EventLines = fcn_INTERNAL_describeEvents(thisShape.Cuts, thisShape.Skeleton);
	% The inward corners, and how fast they move
	startPiece = thisShape.Skeleton(1).polytope(1);
	flagInward = fcn_INTERNAL_findInwardCorners(startPiece.Vertices, startPiece.Faces);
	thisShape.InwardCorners = startPiece.Vertices(flagInward,:);
	thisShape.InwardVelocities = startPiece.vector_direction_of_unit_cut(flagInward,:);
	if any(flagInward)
		thisShape.SpeedLine = sprintf('An inward corner moves faster than any wall: here %.2f m per m of cut (the number by it); the walls move at 1', ...
			max(vecnorm(thisShape.InwardVelocities,2,2)));
	else
		thisShape.SpeedLine = 'All corners point outward here except the one where the arms meet';
	end
	% The check against the cuts worked out by hand
	if ~isempty(shapeInfo.ExpectedCuts)
		thisShape.CheckLine = sprintf('Events at cuts %s m; worked out by hand: %s m (largest difference %.1g m)', ...
			mat2str(thisShape.Cuts',4), mat2str(shapeInfo.ExpectedCuts',4), max(abs(thisShape.Cuts - shapeInfo.ExpectedCuts)));
	else
		thisShape.CheckLine = sprintf('Events at cuts %s m; the first, worked out by hand: %.4g m (difference %.1g m)', ...
			mat2str(thisShape.Cuts',4), shapeInfo.ExpectedFirstCut, abs(thisShape.Cuts(2) - shapeInfo.ExpectedFirstCut));
	end
	shapeData(ith_shape) = thisShape;
end

%% The panels
% Each panel: its narration (Lines), its number of steps, how long each
% step shows while playing, and the function that draws it from scratch.
panels = struct('Lines', {}, 'Nsteps', {}, 'Seconds', {}, 'DrawFcn', {});
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Goal: see what changes when a shape has inward-pointing corners: the shape can split into pieces'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawOriginal(demoAxes, shapeData(1), originalGray, false));
for ith_shape = 1:numel(shapeData)
	thisShape = shapeData(ith_shape);
	% The shape, with its inward corners marked and labelled with their speeds
	panels(end+1) = fcn_INTERNAL_panel({setupLines{ith_shape}; thisShape.SpeedLine}, ...
		1, secondsPerPanel+0.5, @(demoAxes, stepIndex) fcn_INTERNAL_drawOriginal(demoAxes, thisShape, originalGray, true)); %#ok<SAGROW>
	% The shape shrinking, one step per frame
	panels(end+1) = fcn_INTERNAL_panel( ...
		{sprintf('Step %.0f: shrinking; the animation pauses longer where the number of pieces changes', ith_shape)}, ...
		numel(thisShape.FrameCuts), thisShape.FrameDelays, ...
		@(demoAxes, stepIndex) fcn_INTERNAL_drawFrame(demoAxes, thisShape, stepIndex, originalGray)); %#ok<SAGROW>
	% What happened, and the check against the cuts worked out by hand
	panels(end+1) = fcn_INTERNAL_panel([afterLines{ith_shape}; {thisShape.CheckLine}], 1, secondsPerPanel+1, ...
		@(demoAxes, stepIndex) fcn_INTERNAL_drawFrame(demoAxes, thisShape, numel(thisShape.FrameCuts), originalGray)); %#ok<SAGROW>
end
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Summary: an inward corner can hit a wall (split) or another inward corner (they meet); parallel walls leave a line.';
	'The skeleton is still exact: the events matched the cuts worked out by hand. Next: shapes with holes.'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawSummary(demoAxes, shapeData, originalGray));

%% Show the panels
% Plays them in order; the buttons along the bottom go back and forward
fcn_VSkel_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VSkel_nonconvex', StartPanel=startPanel);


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
function stepLines = fcn_INTERNAL_drawOriginal(demoAxes, thisShape, originalGray, flagCorners)
% The shape as given: its area light gray, its walls black; with
% flagCorners, its inward corners circled red and labelled with their
% speeds
fcn_INTERNAL_fillLoops(demoAxes, thisShape.Loops, originalGray, 'The shape (light gray)');
fcn_INTERNAL_drawWalls(demoAxes, thisShape.Loops);
if flagCorners && ~isempty(thisShape.InwardCorners)
	plot(demoAxes, thisShape.InwardCorners(:,1), thisShape.InwardCorners(:,2), 'o', ...
		'Color', [0.8 0.1 0.1], 'MarkerSize', 12, 'LineWidth', 2.5, 'DisplayName', 'Inward corner');
	fcn_INTERNAL_labelSpeeds(demoAxes, thisShape.InwardCorners, thisShape.InwardVelocities);
end
fcn_INTERNAL_setLimits(demoAxes, thisShape.Loops);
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
fcn_INTERNAL_drawWalls(demoAxes, thisShape.Loops);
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
shapeOffsets = [0 3; 12 0; 24 2.5];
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
	wallHandles = fcn_INTERNAL_drawWalls(demoAxes, shiftedLoops);
	if 1==ith_shape
		set(skeletonHandles(1), 'HandleVisibility', 'on', 'DisplayName', 'Vertex skeleton');
	else
		set([fillHandle wallHandles], 'HandleVisibility', 'off');
	end
end
axis(demoAxes, 'equal');
axis(demoAxes, [-1 31 -1 11]);
grid(demoAxes, 'on');
xlabel(demoAxes, 'x (m)');
ylabel(demoAxes, 'y (m)');
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal');
stepLines = {};
end % Ends fcn_INTERNAL_drawSummary

%% fcn_INTERNAL_drawWalls
function wallHandles = fcn_INTERNAL_drawWalls(demoAxes, shapeLoops)
% Every loop's walls in black (one legend entry)
wallHandles = gobjects(1, numel(shapeLoops));
for ith_loop = 1:numel(shapeLoops)
	thisLoop = shapeLoops{ith_loop};
	wallHandles(ith_loop) = plot(demoAxes, thisLoop(:,1), thisLoop(:,2), '-', 'Color', [0 0 0], 'LineWidth', 2, ...
		'DisplayName', 'Walls');
	if ith_loop > 1
		set(wallHandles(ith_loop), 'HandleVisibility', 'off');
	end
end
end % Ends fcn_INTERNAL_drawWalls

%% fcn_INTERNAL_setLimits
function fcn_INTERNAL_setLimits(demoAxes, shapeLoops)
% Equal axes, a grid, and a 1.5 m margin around the shape
allPoints = vertcat(shapeLoops{:});
axis(demoAxes, 'equal');
axis(demoAxes, [min(allPoints(:,1))-1.5 max(allPoints(:,1))+1.5 min(allPoints(:,2))-1.5 max(allPoints(:,2))+1.5]);
grid(demoAxes, 'on');
xlabel(demoAxes, 'x (m)');
ylabel(demoAxes, 'y (m)');
end % Ends fcn_INTERNAL_setLimits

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
% area filled light blue with dark-blue edges. A line segment is two walls
% pressed together, so it is drawn as thick as both walls (twice the edge
% width); a finished point is a dot of that same width (Sean, D027), so a
% collapsed piece still reads as part of the shape, not as a skeleton line.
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
