%% script_demo_VSkel_convex
% Demo: what the vertex skeleton is, shown on a convex shape. Every wall
% is worn away (eroded) inward by the same distance, the cut; the corners
% slide inward, and their paths are the vertex skeleton. The demo shows
% that the corners move at different speeds, that the skeleton is exact
% (not an approximation), that each event rests on a circle touching
% three walls, that the skeleton is found once and then gives the shape at
% any cut almost for free (in your own code, with
% fcn_VSkel_polytopeShrinkFromEdges), and how the animation pauses at each
% event.
%
% How to run: first run script_demo_VSkel from the repo root (it puts
% this repo's folders on the path), then either choose this demo from its
% menu, or type:
%       script_demo_VSkel_convex
% To open it at a given panel (an explanation file names panels), set
% demoStartPanel first, for example:
%       demoStartPanel = 7; script_demo_VSkel_convex
%
% It shows its work in one figure of panels, with buttons along the bottom
% to go back and forward, and to play slower or faster
% (fcn_VSkel_demoPanels); the text at the top narrates each panel and gives
% "Panel 3 of 11, step 7 of 52". It prints nothing to the Command Window.
% It plays by itself, then waits until the figure is closed. Colours: the
% original shape is light gray, the shape at a cut blue, the skeleton
% orange; white is everything that is not the shape.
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
% - rebuilt on fcn_VSkel_demoPanels in the style of the demo 3 pilot
%   % (W021, W024, D026, D027): panels with back and forward buttons, the
%   % original shape light gray, collapsed pieces as thick as the walls
%   % that made them, shorter pauses; a panel showing
%   % fcn_VSkel_polytopeShrinkFromEdges in your own code (Q040 A)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - no dashed or dotted lines (they look like road stripes):
%   % the event circles are solid
%   % (VertexSkeleton L009)

% TO-DO:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
% The reader can pause, step back or slow down at any time, so the pauses
% are short (Sean, D027)
secondsPerPanel = 2.5;        % how long a still panel shows while playing
secondsPerAnimation = 8;      % how long the shrinking animation plays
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
goalText = sprintf('%s: what the vertex skeleton is, on a convex shape', demoLabel);

%% The shape and its skeleton
% A convex shape with six corners and walls of very different lengths (one
% of the library's test shapes), counter-clockwise, with the first corner
% repeated at the end. The skeleton is found once; every panel draws from
% it. It is timed on a second call: MATLAB's first call of a function in
% a session also loads it, which would make the time look larger than the
% work. (Each timing uses its own tic handle, so that a timer the user
% started with a bare tic is left alone.)
shapeLoops = fcn_VSkel_loadTestShape('goofy polytope');
shape = shapeLoops{1};
fcn_VSkel_polytopeFindVertexSkeleton(shape, FigNum=-1); % first call: loads the functions
skeletonTimer = tic;
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(shape, FigNum=-1);
secondsForSkeleton = toc(skeletonTimer);
% A demo runs in the base workspace, where another demo may have left a
% variable of the same name: start each structure fresh
shapeData = struct();
shapeData.Loops = shapeLoops;
shapeData.Cuts = cut_distance;
shapeData.Skeleton = vertexSkeleton;
shapeData.EventLines = fcn_INTERNAL_describeEvents(cut_distance, vertexSkeleton);
[shapeData.FrameCuts, shapeData.FrameDelays] = fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, ...
	TotalSeconds=secondsPerAnimation, ShortPause=0.8, LongPause=1.7, EndHold=0.3, Nframes=50, FigNum=-1);

%% The numbers the panels tell
% Corner speeds: each wall moves 1 m per m of cut, but a corner moves
% along its path at 1/sin(half its angle)
startPiece = vertexSkeleton(1).polytope(1);
cornerSpeeds = vecnorm(startPiece.vector_direction_of_unit_cut, 2, 2);

% Exactness: at a cut of 2 m, each corner of the shrunk shape should be
% exactly 2 m from the nearest original wall. Measure it.
checkCut = 2;
checkDepth = find(cut_distance <= checkCut, 1, 'last');
checkPiece = vertexSkeleton(checkDepth).polytope(1);
checkCorners = checkPiece.Vertices + checkPiece.vector_direction_of_unit_cut*(checkCut - cut_distance(checkDepth));
largestError = max(abs(fcn_INTERNAL_distanceToWalls(checkCorners, shape) - checkCut));

% Event circles: where corners meet, the point is the cut away from three
% walls, so a circle of radius "cut" there touches all three
[eventCenters, eventRadii] = fcn_INTERNAL_eventCircles(cut_distance, vertexSkeleton);

% Found once, then any cut is quick: 200 cuts reusing the skeleton
shapePolytope = struct('vertices', shape);
manyCuts = linspace(0, 0.99*cut_distance(end), 200);
cutsTimer = tic;
for ith_cut = 1:numel(manyCuts)
	fcn_VSkel_polytopeShrinkFromEdges_fast(shapePolytope, manyCuts(ith_cut), ...
		CutDistance=cut_distance, VertexSkeleton=vertexSkeleton, FigNum=-1);
end
secondsForCuts = toc(cutsTimer);
sweepCuts = manyCuts(1:10:end);

% In your own code: the shrunk shape as a polytope structure. A polytope
% is made by filling in its vertices, then letting
% fcn_VSkel_fillPolytopeFieldsFromVertices compute the other fields. The
% call is written out in the panel's narration, as you would type it.
fullPolytope = fcn_VSkel_fillPolytopeFieldsFromVertices(shapePolytope);
shrunkPolytopes = fcn_VSkel_polytopeShrinkFromEdges(fullPolytope, checkCut, ...
	CutDistance=cut_distance, VertexSkeleton=vertexSkeleton);

%% The panels
% Each panel: its narration (Lines), its number of steps, how long each
% step shows while playing, and the function that draws it from scratch.
erosionCuts = 0.5:0.5:4;
panels = struct('Lines', {}, 'Nsteps', {}, 'Seconds', {}, 'DrawFcn', {});
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Goal: see where the corners of a shape go as all its walls are worn away (eroded) inward'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawPanel(demoAxes, shapeData, originalGray, 'base', stepIndex, []));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Setup: a convex shape with 6 corners (the dots), its walls of very different lengths'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawPanel(demoAxes, shapeData, originalGray, 'corners', stepIndex, []));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Step 1: every wall moved inward by 0.5 m, 1 m, 1.5 m, ... (the cut): the shape shrinks and its corners slide inward'}, ...
	numel(erosionCuts), [0.3*ones(1,numel(erosionCuts)-1) secondsPerPanel], ...
	@(demoAxes, stepIndex) fcn_INTERNAL_drawPanel(demoAxes, shapeData, originalGray, 'erosion', stepIndex, erosionCuts));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Step 2: join each corner to where it went: these paths are the vertex skeleton (%.0f events, the last at a cut of %.2f m)', ...
	numel(cut_distance)-1, cut_distance(end))}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawPanel(demoAxes, shapeData, originalGray, 'skeleton', stepIndex, erosionCuts));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Step 3: every wall moves in at 1 m per m of cut, but the corners do not: the numbers are each corner''s speed';
	sprintf('A sharp corner moves faster, at 1/sin(half its angle): here from %.2f to %.2f m per m of cut', min(cornerSpeeds), max(cornerSpeeds))}, ...
	1, secondsPerPanel+0.5, @(demoAxes, stepIndex) fcn_INTERNAL_drawPanel(demoAxes, shapeData, originalGray, 'speeds', stepIndex, []));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Step 4: exact, not an approximation: at a cut of 2 m every corner is 2 m from the nearest wall, to %.1g m (rounding)', largestError);
	'Between events everything moves in straight lines, so each event is solved exactly: no grid, no sampling'}, ...
	1, secondsPerPanel+0.5, @(demoAxes, stepIndex) fcn_INTERNAL_drawPanel(demoAxes, shapeData, originalGray, 'exact', stepIndex, checkCut));
Ncircles = size(eventCenters,1);
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Step 5: at each event two corners meet at a point the same distance from three walls: a circle there touches all three';
	'Three walls fix a circle (x, y, radius: 3 unknowns, 3 equations). The last circle is the largest that fits in the shape'}, ...
	Ncircles, [0.6*ones(1,Ncircles-1) secondsPerPanel+0.5], ...
	@(demoAxes, stepIndex) fcn_INTERNAL_drawPanel(demoAxes, shapeData, originalGray, 'circles', stepIndex, {eventCenters, eventRadii}));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Step 6: the skeleton is found once (%.2f s here); then the shape at any cut is just each corner moved along its path', secondsForSkeleton);
	sprintf('200 different cuts took %.3f s in all (%.2f ms each): no new geometry to solve. Shown: every 10th of them', secondsForCuts, 1000*secondsForCuts/numel(manyCuts))}, ...
	numel(sweepCuts), [0.1*ones(1,numel(sweepCuts)-1) secondsPerPanel+0.5], ...
	@(demoAxes, stepIndex) fcn_INTERNAL_drawPanel(demoAxes, shapeData, originalGray, 'sweep', stepIndex, sweepCuts));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Step 7: in your own code, polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(struct(''vertices'', shape)); then';
	'shrunk = fcn_VSkel_polytopeShrinkFromEdges(polytope, 2, CutDistance=cut_distance, VertexSkeleton=vertexSkeleton)';
	sprintf('gives the shape at a cut of 2 m as a polytope structure (vertices, area, ...): %.0f corners, area %.1f m^2 (was %.1f m^2)', ...
	size(shrunkPolytopes(1).vertices,1)-1, shrunkPolytopes(1).area, fullPolytope.area)}, ...
	1, secondsPerPanel+1, @(demoAxes, stepIndex) fcn_INTERNAL_drawPanel(demoAxes, shapeData, originalGray, 'structure', stepIndex, shrunkPolytopes));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Step 8: the animation, with a short pause at each event (corners merge) and a longer one if the pieces change'}, ...
	numel(shapeData.FrameCuts), shapeData.FrameDelays, ...
	@(demoAxes, stepIndex) fcn_INTERNAL_drawPanel(demoAxes, shapeData, originalGray, 'frame', stepIndex, []));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Summary: the skeleton is the exact path of every corner under erosion; corners move at 1/sin(half their angle);';
	'each event is a circle touching three walls; found once, it gives the shape at any cut. Next: a non-convex shape.'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawPanel(demoAxes, shapeData, originalGray, 'summary', stepIndex, {eventCenters, eventRadii}));

%% Show the panels
% Plays them in order; the buttons along the bottom go back and forward
fcn_VSkel_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VSkel_convex', StartPanel=startPanel);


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

%% fcn_INTERNAL_drawPanel
function stepLines = fcn_INTERNAL_drawPanel(demoAxes, shapeData, originalGray, panelKind, stepIndex, extra)
% Draws one panel of this demo from scratch. Every panel starts from the
% original shape (light gray, black walls); panelKind says what goes on
% top, and extra carries what that kind needs (cuts, circles, polytopes).
shape = shapeData.Loops{1};
cuts = shapeData.Cuts;
skeleton = shapeData.Skeleton;
stepLines = {};
fcn_INTERNAL_fillLoops(demoAxes, shapeData.Loops, originalGray, 'The shape');
switch panelKind
	case 'base'
		% the shape alone
	case 'corners'
		plot(demoAxes, shape(1:end-1,1), shape(1:end-1,2), 'k.', 'MarkerSize', 22, 'DisplayName', 'Corners');
	case 'erosion'
		% the outlines at the first stepIndex cuts
		for ith_cut = 1:stepIndex
			outlineHandles = fcn_INTERNAL_drawShapeAtCut(demoAxes, cuts, skeleton, extra(ith_cut), 'none', [0.3 0.55 0.85], 1);
			if 1==ith_cut
				set(outlineHandles(end), 'HandleVisibility', 'on', 'DisplayName', 'Eroded by 0.5, 1, 1.5 ... m');
			end
		end
		stepLines = {sprintf('Now: walls moved in by %.1f m', extra(stepIndex))};
	case 'skeleton'
		for ith_cut = 1:numel(extra)
			outlineHandles = fcn_INTERNAL_drawShapeAtCut(demoAxes, cuts, skeleton, extra(ith_cut), 'none', [0.3 0.55 0.85], 1);
		end
		set(outlineHandles(end), 'HandleVisibility', 'on', 'DisplayName', 'Eroded by 0.5, 1, 1.5 ... m');
		fcn_INTERNAL_drawSkeleton(demoAxes, cuts, skeleton, cuts(end), 'Vertex skeleton');
	case 'speeds'
		fcn_INTERNAL_drawSkeleton(demoAxes, cuts, skeleton, cuts(end), 'Vertex skeleton');
		fcn_INTERNAL_labelSpeeds(demoAxes, skeleton(1).polytope(1).Vertices, skeleton(1).polytope(1).vector_direction_of_unit_cut);
	case 'exact'
		fcn_INTERNAL_drawSkeleton(demoAxes, cuts, skeleton, cuts(end), 'Vertex skeleton');
		checkHandles = fcn_INTERNAL_drawShapeAtCut(demoAxes, cuts, skeleton, extra, [0.7 0.82 0.95], [0 0.25 0.6], 3);
		set(checkHandles(end), 'HandleVisibility', 'on', 'DisplayName', sprintf('Cut of %.0f m', extra));
	case 'circles'
		fcn_INTERNAL_drawSkeleton(demoAxes, cuts, skeleton, cuts(end), 'Vertex skeleton');
		[eventCenters, eventRadii] = extra{:};
		for ith_event = 1:stepIndex
			circleHandle = fcn_INTERNAL_drawCircle(demoAxes, eventCenters(ith_event,:), eventRadii(ith_event), [0.1 0.6 0.3]);
			if 1==ith_event
				set(circleHandle, 'HandleVisibility', 'on', 'DisplayName', 'Circle at each event');
			end
		end
		stepLines = {sprintf('Now: event %.0f of %.0f, a circle of radius %.2f m (the cut there)', stepIndex, numel(eventRadii), eventRadii(stepIndex))};
	case 'sweep'
		fcn_INTERNAL_drawSkeleton(demoAxes, cuts, skeleton, cuts(end), 'Vertex skeleton');
		sweepHandles = fcn_INTERNAL_drawShapeAtCut(demoAxes, cuts, skeleton, extra(stepIndex), [0.7 0.82 0.95], [0 0.25 0.6], 3);
		set(sweepHandles(end), 'HandleVisibility', 'on', 'DisplayName', 'Shape at this cut');
		stepLines = {sprintf('Now at cut %.2f m', extra(stepIndex))};
	case 'structure'
		% The polytope the function returned, filled blue, with its
		% corners, drawn from its own vertices field
		shrunkPolytopes = extra;
		for ith_piece = 1:numel(shrunkPolytopes)
			pieceVertices = shrunkPolytopes(ith_piece).vertices;
			fillHandle = fill(demoAxes, pieceVertices(:,1), pieceVertices(:,2), [0.7 0.82 0.95], 'EdgeColor', [0 0.25 0.6], 'LineWidth', 3);
			set(fillHandle, 'DisplayName', 'shrunk(1).vertices');
			plot(demoAxes, pieceVertices(1:end-1,1), pieceVertices(1:end-1,2), '.', 'Color', [0 0.25 0.6], 'MarkerSize', 22, 'HandleVisibility', 'off');
			% The area, written just below the piece
			text(demoAxes, mean(pieceVertices(1:end-1,1)), min(pieceVertices(:,2)) - 0.8, ...
				sprintf('shrunk(1).area = %.1f m^2', shrunkPolytopes(ith_piece).area), 'HorizontalAlignment', 'center', ...
				'FontWeight', 'bold', 'Color', [0 0.25 0.6]);
		end
	case 'frame'
		% One frame of the shrinking: the skeleton so far and the shape at
		% this cut; the step line gives the cut and the latest event
		thisCut = shapeData.FrameCuts(stepIndex);
		fcn_INTERNAL_drawSkeleton(demoAxes, cuts, skeleton, thisCut, 'Skeleton so far');
		fcn_INTERNAL_drawShapeAtCut(demoAxes, cuts, skeleton, thisCut, [0.7 0.82 0.95], [0 0.25 0.6], 3);
		plot(demoAxes, NaN, NaN, 's', 'MarkerSize', 10, 'MarkerFaceColor', [0.7 0.82 0.95], 'MarkerEdgeColor', [0 0.25 0.6], ...
			'DisplayName', 'Shape at this cut'); % a legend entry for the blue pieces
		eventIndex = find(cuts(2:end) <= thisCut + 1E-9*max(1,thisCut), 1, 'last');
		if isempty(eventIndex)
			latestEvent = 'Latest event: none yet';
		else
			latestEvent = sprintf('Latest event, at cut %.3f m: %s', cuts(eventIndex+1), shapeData.EventLines{eventIndex});
		end
		stepLines = {sprintf('Now at cut %.2f m.   %s', thisCut, latestEvent)};
	case 'summary'
		fcn_INTERNAL_drawSkeleton(demoAxes, cuts, skeleton, cuts(end), 'Vertex skeleton');
		[eventCenters, eventRadii] = extra{:};
		for ith_event = 1:numel(eventRadii)
			circleHandle = fcn_INTERNAL_drawCircle(demoAxes, eventCenters(ith_event,:), eventRadii(ith_event), [0.1 0.6 0.3]);
			if 1==ith_event
				set(circleHandle, 'HandleVisibility', 'on', 'DisplayName', 'Circle at each event');
			end
		end
		fcn_INTERNAL_labelSpeeds(demoAxes, skeleton(1).polytope(1).Vertices, skeleton(1).polytope(1).vector_direction_of_unit_cut);
end
% The original walls on top, black
plot(demoAxes, shape(:,1), shape(:,2), '-', 'Color', [0 0 0], 'LineWidth', 2, 'DisplayName', 'Walls');
axis(demoAxes, 'equal');
axis(demoAxes, [-2 12 -1 18]);
grid(demoAxes, 'on');
xlabel(demoAxes, 'x (m)');
ylabel(demoAxes, 'y (m)');
legend(demoAxes, 'Location', 'eastoutside');
end % Ends fcn_INTERNAL_drawPanel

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
% A thin circle, with a dot at its center, kept out of the legend
angles = linspace(0, 2*pi, 120)';
circleHandle = plot(demoAxes, center(1) + radius*cos(angles), center(2) + radius*sin(angles), '-', ...
	'Color', lineColor, 'LineWidth', 1.5, 'HandleVisibility', 'off');
plot(demoAxes, center(1), center(2), '.', 'Color', lineColor, 'MarkerSize', 14, 'HandleVisibility', 'off');
end % Ends fcn_INTERNAL_drawCircle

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
function lineHandle = fcn_INTERNAL_drawSkeleton(demoAxes, cut_distance, vertexSkeleton, upToCut, legendText)
% Draws the path of every corner from the start up to the cut upToCut, in
% orange, as one line with NaN gaps (so even a large skeleton draws
% quickly), in the legend as legendText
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
xValues = [pathStarts(:,1) pathEnds(:,1) nan(size(pathStarts,1),1)]';
yValues = [pathStarts(:,2) pathEnds(:,2) nan(size(pathStarts,1),1)]';
lineHandle = plot(demoAxes, [NaN; xValues(:)], [NaN; yValues(:)], '-', 'Color', [0.9 0.4 0.1], 'LineWidth', 1.5, ...
	'DisplayName', legendText);
end % Ends fcn_INTERNAL_drawSkeleton

%% fcn_INTERNAL_drawShapeAtCut
function lineHandles = fcn_INTERNAL_drawShapeAtCut(demoAxes, cut_distance, vertexSkeleton, thisCut, faceColor, edgeColor, edgeWidth)
% Draws every piece of the shape at the cut thisCut: pieces with area
% filled with faceColor ('none' for outlines only), holes left white, edges
% edgeWidth wide. A line segment is two walls pressed together, so it is
% drawn twice as wide; a finished point is a dot of that same width (Sean,
% D027), so a collapsed piece still reads as part of the shape. Returns
% the handles of everything drawn, all out of the legend (the last one is
% an outline, for the caller to name).
thisDepth = find(cut_distance <= thisCut + 1E-12, 1, 'last');
collapsedWidth = 2*edgeWidth; % two walls together: line segments, and the dots' diameter
lineHandles = gobjects(1,0);
for ith_piece = 1:numel(vertexSkeleton(thisDepth).polytope)
	thisPiece = vertexSkeleton(thisDepth).polytope(ith_piece);
	movedVertices = thisPiece.Vertices + thisPiece.vector_direction_of_unit_cut*(thisCut - cut_distance(thisDepth));
	if isempty(thisPiece.Faces)
		lineHandles(end+1) = plot(demoAxes, movedVertices(:,1), movedVertices(:,2), 'o', 'MarkerSize', collapsedWidth, ...
			'MarkerFaceColor', edgeColor, 'MarkerEdgeColor', 'none', 'HandleVisibility', 'off'); %#ok<AGROW>
		continue
	end
	pieceLoops = fcn_VSkel_polytopeLoopsFromFaces(movedVertices, thisPiece.Faces, FigNum=-1);
	flagHasArea = cellfun(@(oneLoop) size(oneLoop,1) > 3, pieceLoops);
	if any(flagHasArea) && ~strcmp(faceColor, 'none')
		lineHandles(end+1) = fcn_INTERNAL_fillLoops(demoAxes, pieceLoops(flagHasArea), faceColor, ''); %#ok<AGROW>
	end
	for ith_loop = 1:numel(pieceLoops)
		if flagHasArea(ith_loop)
			loopWidth = edgeWidth;
		else
			loopWidth = collapsedWidth; % a line segment: two walls together
		end
		lineHandles(end+1) = plot(demoAxes, pieceLoops{ith_loop}(:,1), pieceLoops{ith_loop}(:,2), '-', ...
			'Color', edgeColor, 'LineWidth', loopWidth, 'HandleVisibility', 'off'); %#ok<AGROW>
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
