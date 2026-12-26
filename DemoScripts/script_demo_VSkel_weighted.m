%% script_demo_VSkel_weighted
% Demo: the weighted vertex skeleton. So far every wall moved inward at
% the same speed. With fcn_VSkel_polytopeFindWeightedSkeleton each wall
% gets its own speed, its weight: after a "time" t, wall i has moved in by
% weight(i)*t. A wall to keep away from (a drop-off, a hot oven, a busy
% aisle) gets a larger weight, so the shrunk shape, and its middle line,
% keep further from it. Walls and paths are coloured by weight, light blue
% (low) to dark blue (high), as fcn_VSkel_animateVertexSkeleton does with
% its Weights option; the skeleton with every weight 1 is drawn in
% light gray on each example, for comparison.
%
% How to run: first run script_demo_VSkel from the repo root (it puts
% this repo's folders on the path), then either choose this demo from its
% menu, or type:
%       script_demo_VSkel_weighted
% To open it at a given panel (an explanation file names panels), set
% demoStartPanel first, for example:
%       demoStartPanel = 10; script_demo_VSkel_weighted
%
% It shows its work in one figure of panels, with buttons along the bottom
% to go back and forward, and to play slower or faster
% (fcn_VSkel_demoPanels); the text at the top narrates each panel and gives
% "Panel 4 of 18, step 7 of 52". It prints nothing to the Command Window.
% It plays by itself, then waits until the figure is closed. Colours: the
% original shape's area light gray, the shape at the present time pale
% blue; walls, edges and paths by weight (light to dark blue); the
% all-weights-1 skeleton light gray; white is everything that is
% not the shape.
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
% - rebuilt on fcn_VSkel_demoPanels in the style of the demo 3 pilot
%   % (W021, W024, D026, D027), with Sean's T004 notes (W023): walls and
%   % the shrinking shape's edges thick (4 points) so the weight colours
%   % show, collapsed pieces as thick as the two walls that made them,
%   % skeleton lines thin; the all-weights-1 skeleton in light gray on
%   % each example, with a note at the bottom; shorter pauses
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the "not supported" panel's narration: parallel walls of different
%   % weights are now merged (ParallelWeightRule), no longer an error
%   % (VertexSkeleton W017, W036 task 4)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - panel 12 shows a weighted shape with a hole, which the function now
%   % takes, in place of the error it used to give (VertexSkeleton W042)
% - shapes with holes are now two examples of their own, each with a setup,
%   % an animation and a result like the first three (Sean, 2026-12-26 5:22
%   % AM): a room with one pillar, and a room with two pillars of different
%   % weights. Panels 12 to 17; the summary is panel 18 and shows all five
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - no dashed or dotted lines (they look like road stripes):
%   % the all-weights-1 skeleton is solid light gray
%   % (VertexSkeleton L009)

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
weightRange = [1 3];          % the weights used below run from 1 to 3; colours span this range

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
goalText = sprintf('%s: the weighted skeleton: walls that move inward at different speeds', demoLabel);

%% The five weighted shapes
% 1. A 10 x 5 rectangle; edge 1 (the bottom wall) gets weight 3.
% 2. The library's 'two rooms' test shape: two 4 x 4 rooms joined by a
%    corridor 1 m wide; edge 3 (the corridor's bottom wall) gets weight 3.
% 3. The library's 'showcase floor plan': the corridor's bottom wall (edge
%    3) gets weight 3; the room's left wall (edge 22) and the wing's right
%    wall (edge 11) get weight 2; the rest keep weight 1.
% 4. The library's 'ring', a shape with a hole: a 10 x 5 room with a pillar
%    in the middle. The pillar's four walls get weight 3, the room's 1.
% 5. A 16 x 9 room with two pillars: a square one whose walls get weight 3,
%    and a diamond whose walls keep weight 1, like the room's.
% Each shape is a cell array of loops: the outline counter-clockwise, then
% any holes, clockwise. Its weights are one list per loop, in the same
% order, with one weight per edge.
rectangle = [0 0; 10 0; 10 5; 0 5; 0 0];
twoPillarRoom = {[0 0; 16 0; 16 9; 0 9; 0 0], [3 3.5; 3 5.5; 5 5.5; 5 3.5; 3 3.5], [9.5 4.5; 10.5 5.5; 11.5 4.5; 10.5 3.5; 9.5 4.5]};
allShapes = {{rectangle}, fcn_VSkel_loadTestShape('two rooms'), fcn_VSkel_loadTestShape('showcase floor plan'), ...
	fcn_VSkel_loadTestShape('ring'), twoPillarRoom};
allWeights = cell(1,numel(allShapes));
for ith_shape = 1:numel(allShapes)
	allWeights{ith_shape} = cellfun(@(oneLoop) ones(size(oneLoop,1)-1,1), allShapes{ith_shape}, 'UniformOutput', false);
end
allWeights{1}{1}(1) = 3;
allWeights{2}{1}(3) = 3;
allWeights{3}{1}(3) = 3;
allWeights{3}{1}([11 22]) = 2;
allWeights{4}{2}(:) = 3;
allWeights{5}{2}(:) = 3;

%% The skeletons, weighted and with every weight 1, and the animations' timing
% Each skeleton is found once; every panel below draws from it.
shapeData = struct('Loops', {}, 'Weights', {}, 'WallColors', {}, 'Cuts', {}, 'Skeleton', {}, ...
	'EqualCuts', {}, 'EqualSkeleton', {}, 'FrameCuts', {}, 'FrameDelays', {}, 'EventLines', {});
for ith_shape = 1:numel(allShapes)
	% A demo runs in the base workspace, where another demo may have left
	% a variable of the same name: start each structure fresh
	thisShape = struct();
	thisShape.Loops = allShapes{ith_shape};
	thisShape.Weights = allWeights{ith_shape};
	% One colour per wall, the walls counted on from loop to loop, as the
	% skeleton's field wallIndex counts them
	thisShape.WallColors = fcn_INTERNAL_wallColors(vertcat(thisShape.Weights{:}), weightRange);
	[thisShape.Cuts, thisShape.Skeleton] = fcn_VSkel_polytopeFindWeightedSkeleton(thisShape.Loops, Weights=thisShape.Weights, FigNum=-1);
	[thisShape.EqualCuts, thisShape.EqualSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton(thisShape.Loops, FigNum=-1); % every weight 1
	[thisShape.FrameCuts, thisShape.FrameDelays] = fcn_VSkel_animateVertexSkeleton(thisShape.Cuts, thisShape.Skeleton, ...
		TotalSeconds=secondsPerAnimation, ShortPause=0.8, LongPause=1.7, EndHold=0.3, Nframes=50, FigNum=-1);
	thisShape.EventLines = fcn_INTERNAL_describeEvents(thisShape.Cuts, thisShape.Skeleton);
	shapeData(ith_shape) = thisShape;
end

% The numbers the panels tell
rectangleLineHeight = fcn_INTERNAL_heightOfFirstLine(shapeData(1).Cuts, shapeData(1).Skeleton);
twoRoomsLineHeight = fcn_INTERNAL_heightOfFirstLine(shapeData(2).Cuts, shapeData(2).Skeleton);
% Shapes 4 and 5: the first event is the gap between a pillar's wall (weight
% 3) and the room's (weight 1) closing, at a distance of 3t from the pillar
% and t from the room's wall
ringGapTime = shapeData(4).Cuts(2);
twoPillarGapTime = shapeData(5).Cuts(2);

%% The panels
% Each panel: its narration (Lines), its number of steps, how long each
% step shows while playing, and the function that draws it from scratch.
setupLines = {
	{'Step 1: the bottom wall (dark blue) gets weight 3: it moves in 3 m for every 1 m of the other walls';
	'Each corner now moves in the direction that keeps it on both of its moving walls'};
	{'Step 2: two 4 x 4 m rooms joined by a corridor 1 m wide; the corridor''s bottom wall gets weight 3'};
	{'Step 3: a floor plan; the corridor''s bottom wall has weight 3, the room''s left wall and the wing''s right wall weight 2'};
	{'Step 4: a shape with a hole: a 10 x 5 m room with a pillar in the middle; the pillar''s walls get weight 3';
	'A hole''s walls move out from it, into the room, each at its own weight'};
	{'Step 5: two holes with different weights: the square pillar is dangerous (weight 3), the diamond is not (weight 1)'}};
animationLines = {'Step 1: shrinking with the bottom wall at weight 3';
	'Step 2: shrinking with the corridor''s bottom wall at weight 3';
	'Step 3: shrinking with three levels of weight';
	'Step 4: shrinking with the pillar''s walls at weight 3';
	'Step 5: shrinking with one pillar at weight 3 and one at weight 1'};
afterLines = {
	{sprintf('Step 1: the rectangle squeezed to a line at t = %.2f, at height %.2f m (2.5 m with all weights 1, gray):', shapeData(1).Cuts(2), rectangleLineHeight);
	sprintf('%.2f m from the weight-3 wall and %.2f m from the top: three times as far from the dangerous wall', rectangleLineHeight, 5-rectangleLineHeight)};
	{sprintf('Step 2: the corridor closed at t = %.2f (0.5 with all weights 1), on a line at y = %.2f m (2.00 with all weights 1, gray):', shapeData(2).Cuts(2), twoRoomsLineHeight);
	'a robot following the middle line keeps 3 times as far from the weighted wall as from the other'};
	{sprintf('Step 3: %.0f events, the last at t = %.2f. Each edge keeps its wall''s colour through every split,', numel(shapeData(3).Cuts)-1, shapeData(3).Cuts(end));
	'and each path takes the colour of the walls that move its corner: the skeleton bends away from the heavy walls (gray: all weights 1)'};
	{sprintf('Step 4: the gaps above and below the pillar closed at t = %.2f, %.2f m from the pillar and %.2f m from the walls', ringGapTime, 3*ringGapTime, ringGapTime);
	'The skeleton is a loop round the pillar: a walkway, pushed away from it (0.50 m from both with all weights 1, gray)'};
	{sprintf('Step 5: left of the square pillar, the line runs %.2f m from it and %.2f m from the room''s wall: 3 times as far', 3*twoPillarGapTime, twoPillarGapTime);
	'On the far side of the diamond (weight 1, like the room) the path has not moved: it covers the gray one'}};

panels = struct('Lines', {}, 'Nsteps', {}, 'Seconds', {}, 'DrawFcn', {});
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Goal: keep the shrunk shape, and its middle line, further from walls that are dangerous, by giving them a larger weight'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawEqual(demoAxes, shapeData(1), originalGray));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Setup: a 10 x 5 m rectangle, every wall with weight 1: the ordinary skeleton, its middle line at y = 2.5 m';
	'With weights, the "cut" becomes a time t: after time t, a wall of weight w has moved in by w*t'}, ...
	1, secondsPerPanel+0.5, @(demoAxes, stepIndex) fcn_INTERNAL_drawEqual(demoAxes, shapeData(1), originalGray));
for ith_shape = 1:numel(shapeData)
	thisShape = shapeData(ith_shape);
	panels(end+1) = fcn_INTERNAL_panel(setupLines{ith_shape}, 1, secondsPerPanel, ...
		@(demoAxes, stepIndex) fcn_INTERNAL_drawFrame(demoAxes, thisShape, 1, originalGray, weightRange)); %#ok<SAGROW>
	panels(end+1) = fcn_INTERNAL_panel(animationLines(ith_shape), numel(thisShape.FrameCuts), thisShape.FrameDelays, ...
		@(demoAxes, stepIndex) fcn_INTERNAL_drawFrame(demoAxes, thisShape, stepIndex, originalGray, weightRange)); %#ok<SAGROW>
	panels(end+1) = fcn_INTERNAL_panel(afterLines{ith_shape}, 1, secondsPerPanel+1, ...
		@(demoAxes, stepIndex) fcn_INTERNAL_drawFrame(demoAxes, thisShape, numel(thisShape.FrameCuts), originalGray, weightRange)); %#ok<SAGROW>
end
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Summary: a wall''s weight is its inward speed; heavier walls, a hole''s too, push the shape and its middle line away.';
	'The same output form as the ordinary skeleton, so plotting, animation and pruning work unchanged.';
	'(Two walls of different weights that come onto one straight line are merged into one: option ParallelWeightRule)'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawSummary(demoAxes, shapeData, originalGray, weightRange));

%% Show the panels
% Plays them in order; the buttons along the bottom go back and forward
fcn_VSkel_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VSkel_weighted', StartPanel=startPanel);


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

%% fcn_INTERNAL_drawEqual
function stepLines = fcn_INTERNAL_drawEqual(demoAxes, thisShape, originalGray)
% The shape with every weight 1: its area light gray, its walls black, its
% (ordinary) skeleton orange
fcn_INTERNAL_fillLoops(demoAxes, thisShape.Loops, originalGray, 'The shape');
skeletonHandles = fcn_INTERNAL_drawSkeleton(demoAxes, thisShape.EqualCuts, thisShape.EqualSkeleton, thisShape.EqualCuts(end), [0.9 0.4 0.1], []);
set(skeletonHandles(1), 'HandleVisibility', 'on', 'DisplayName', 'Skeleton, all weights 1');
plot(demoAxes, thisShape.Loops{1}(:,1), thisShape.Loops{1}(:,2), '-', 'Color', [0 0 0], 'LineWidth', 2, 'DisplayName', 'Walls');
fcn_INTERNAL_setLimits(demoAxes, thisShape.Loops);
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal');
stepLines = {};
end % Ends fcn_INTERNAL_drawEqual

%% fcn_INTERNAL_drawFrame
function stepLines = fcn_INTERNAL_drawFrame(demoAxes, thisShape, stepIndex, originalGray, weightRange)
% One frame of the weighted shrinking: the original area light gray; the
% all-weights-1 skeleton light gray, for comparison; the original
% walls thick in their weight colours; the weighted skeleton so far, thin,
% each path in the average colour of its walls; the shape at this time
% pale blue with thick edges in their walls' colours. A colour bar gives
% the weights; a note at the bottom names the gray skeleton.
thisTime = thisShape.FrameCuts(stepIndex);
fcn_INTERNAL_fillLoops(demoAxes, thisShape.Loops, originalGray, 'Original shape');
equalHandles = fcn_INTERNAL_drawSkeleton(demoAxes, thisShape.EqualCuts, thisShape.EqualSkeleton, thisShape.EqualCuts(end), [0.72 0.72 0.72], []);
set(equalHandles(1), 'HandleVisibility', 'on', 'DisplayName', 'Skeleton, all weights 1');
fcn_INTERNAL_drawWeightedWalls(demoAxes, thisShape.Loops, thisShape.WallColors);
fcn_INTERNAL_drawSkeleton(demoAxes, thisShape.Cuts, thisShape.Skeleton, thisTime, [], thisShape.WallColors);
plot(demoAxes, NaN, NaN, '-', 'Color', [0.26 0.57 0.78], 'LineWidth', 1.5, 'DisplayName', 'Weighted skeleton (by weight)');
fcn_INTERNAL_drawShapeAtCut(demoAxes, thisShape.Cuts, thisShape.Skeleton, thisTime, thisShape.WallColors);
plot(demoAxes, NaN, NaN, 's', 'MarkerSize', 10, 'MarkerFaceColor', [0.88 0.93 0.99], 'MarkerEdgeColor', [0.26 0.57 0.78], ...
	'DisplayName', 'Shape at this time'); % a legend entry for the pale-blue pieces
fcn_INTERNAL_setLimits(demoAxes, thisShape.Loops);
fcn_INTERNAL_addColorBar(demoAxes, weightRange);
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal');
fcn_INTERNAL_noteBelow(demoAxes, thisShape.Loops, 'Light gray: the skeleton with every weight 1, for comparison');
% The latest event at or before this time
eventIndex = find(thisShape.Cuts(2:end) <= thisTime + 1E-9*max(1,thisTime), 1, 'last');
if isempty(eventIndex)
	latestEvent = 'Latest event: none yet';
else
	latestEvent = sprintf('Latest event, at time t = %.3f: %s', thisShape.Cuts(eventIndex+1), thisShape.EventLines{eventIndex});
end
stepLines = {sprintf('Now at time t = %.2f.   %s', thisTime, latestEvent)};
end % Ends fcn_INTERNAL_drawFrame

%% fcn_INTERNAL_drawSummary
function stepLines = fcn_INTERNAL_drawSummary(demoAxes, shapeData, originalGray, weightRange)
% The five weighted shapes side by side (those with holes on the lower
% row), each with its whole weighted skeleton and, light gray, its
% all-weights-1 skeleton
summaryOffsets = [0 14.5; 12 15; 26 11.5; 5 2; 23 0];
for ith_shape = 1:numel(shapeData)
	thisShape = fcn_INTERNAL_shiftShape(shapeData(ith_shape), summaryOffsets(ith_shape,:));
	fillHandle = fcn_INTERNAL_fillLoops(demoAxes, thisShape.Loops, originalGray, 'The shapes');
	equalHandles = fcn_INTERNAL_drawSkeleton(demoAxes, thisShape.EqualCuts, thisShape.EqualSkeleton, thisShape.EqualCuts(end), [0.72 0.72 0.72], []);
	fcn_INTERNAL_drawWeightedWalls(demoAxes, thisShape.Loops, thisShape.WallColors);
	fcn_INTERNAL_drawSkeleton(demoAxes, thisShape.Cuts, thisShape.Skeleton, thisShape.Cuts(end), [], thisShape.WallColors);
	if 1==ith_shape
		set(equalHandles(1), 'HandleVisibility', 'on', 'DisplayName', 'Skeleton, all weights 1');
		plot(demoAxes, NaN, NaN, '-', 'Color', [0.26 0.57 0.78], 'LineWidth', 1.5, 'DisplayName', 'Weighted skeleton (by weight)');
	else
		set(fillHandle, 'HandleVisibility', 'off');
	end
end
axis(demoAxes, 'equal');
axis(demoAxes, [-1 47 -3.5 26.5]);
grid(demoAxes, 'on');
xlabel(demoAxes, 'x (m)');
ylabel(demoAxes, 'y (m)');
fcn_INTERNAL_addColorBar(demoAxes, weightRange);
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal');
text(demoAxes, 23, -2,'Light gray: each shape''s skeleton with every weight 1, for comparison', ...
	'HorizontalAlignment', 'center', 'FontAngle', 'italic', 'Color', [0.35 0.35 0.35]);
stepLines = {};
end % Ends fcn_INTERNAL_drawSummary

%% fcn_INTERNAL_shiftShape
function thisShape = fcn_INTERNAL_shiftShape(thisShape, offset)
% The shape and both its skeletons moved by offset
thisShape.Loops = cellfun(@(oneLoop) oneLoop + offset, thisShape.Loops, 'UniformOutput', false);
skeletonFields = {'Skeleton', 'EqualSkeleton'};
for ith_field = 1:numel(skeletonFields)
	thisSkeleton = thisShape.(skeletonFields{ith_field});
	for ith_depth = 1:numel(thisSkeleton)
		for ith_piece = 1:numel(thisSkeleton(ith_depth).polytope)
			thisSkeleton(ith_depth).polytope(ith_piece).Vertices = thisSkeleton(ith_depth).polytope(ith_piece).Vertices + offset;
		end
	end
	thisShape.(skeletonFields{ith_field}) = thisSkeleton;
end
end % Ends fcn_INTERNAL_shiftShape

%% fcn_INTERNAL_drawWeightedWalls
function fcn_INTERNAL_drawWeightedWalls(demoAxes, shapeLoops, wallColors)
% The original walls of every loop, each thick (4 points) in its weight's
% colour, out of the legend (the colour bar explains them). wallColors has
% one row per wall, counted on from loop to loop
wallNumber = 0;
for ith_loop = 1:numel(shapeLoops)
	closedLoop = shapeLoops{ith_loop};
	for ith_wall = 1:size(closedLoop,1)-1
		wallNumber = wallNumber + 1;
		plot(demoAxes, closedLoop(ith_wall:ith_wall+1,1), closedLoop(ith_wall:ith_wall+1,2), '-', 'Color', wallColors(wallNumber,:), ...
			'LineWidth', 4, 'HandleVisibility', 'off');
	end
end
end % Ends fcn_INTERNAL_drawWeightedWalls

%% fcn_INTERNAL_setLimits
function fcn_INTERNAL_setLimits(demoAxes, shapeLoops)
% Equal axes, a grid, and a margin around the shape (more below it, for
% the note)
allPoints = vertcat(shapeLoops{:});
axis(demoAxes, 'equal');
axis(demoAxes, [min(allPoints(:,1))-1 max(allPoints(:,1))+1 min(allPoints(:,2))-1.6 max(allPoints(:,2))+1]);
grid(demoAxes, 'on');
xlabel(demoAxes, 'x (m)');
ylabel(demoAxes, 'y (m)');
end % Ends fcn_INTERNAL_setLimits

%% fcn_INTERNAL_noteBelow
function fcn_INTERNAL_noteBelow(demoAxes, shapeLoops, noteText)
% A short note in italics just below the shape, inside the axes
allPoints = vertcat(shapeLoops{:});
text(demoAxes, mean([min(allPoints(:,1)) max(allPoints(:,1))]), min(allPoints(:,2)) - 0.9, noteText, ...
	'HorizontalAlignment', 'center', 'FontAngle', 'italic', 'Color', [0.35 0.35 0.35]);
end % Ends fcn_INTERNAL_noteBelow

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
% NaN gaps, so that even a large skeleton draws quickly. Thin (1.5
% points), and out of the legend until the caller names a line.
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
function fcn_INTERNAL_drawShapeAtCut(demoAxes, cut_distance, vertexSkeleton, thisCut, wallColors)
% Draws every piece of the shape at the time thisCut: pieces with area
% filled pale blue, each edge thick (4 points) in its wall's colour (the
% pieces carry the field wallIndex). A line segment is two walls pressed
% together, so its edges are drawn twice as thick (8 points); a finished
% point is a dark dot of that same width (Sean, D027).
thisDepth = find(cut_distance <= thisCut + 1E-12, 1, 'last');
edgeWidth = 4;                % line width (in points) of one wall of the shape at this time
collapsedWidth = 2*edgeWidth; % two walls together: line segments, and the dots' diameter
for ith_piece = 1:numel(vertexSkeleton(thisDepth).polytope)
	thisPiece = vertexSkeleton(thisDepth).polytope(ith_piece);
	movedVertices = thisPiece.Vertices + thisPiece.vector_direction_of_unit_cut*(thisCut - cut_distance(thisDepth));
	if isempty(thisPiece.Faces)
		plot(demoAxes, movedVertices(:,1), movedVertices(:,2), 'o', 'MarkerSize', collapsedWidth, ...
			'MarkerFaceColor', [0.03 0.19 0.42], 'MarkerEdgeColor', 'none', 'HandleVisibility', 'off');
		continue
	end
	pieceLoops = fcn_VSkel_polytopeLoopsFromFaces(movedVertices, thisPiece.Faces, FigNum=-1);
	flagHasArea = cellfun(@(oneLoop) size(oneLoop,1) > 3, pieceLoops);
	if any(flagHasArea)
		fcn_INTERNAL_fillLoops(demoAxes, pieceLoops(flagHasArea), [0.88 0.93 0.99], '');
	end
	if any(flagHasArea)
		faceWidth = edgeWidth;
	else
		faceWidth = collapsedWidth; % a line segment: two walls together
	end
	% The heaviest (darkest) walls last: in a line segment the two walls lie
	% on top of each other, and the heavier one is then the one seen
	[~, drawOrder] = sort(sum(wallColors(thisPiece.wallIndex,:),2), 'descend');
	for ith_face = drawOrder'
		faceEnds = movedVertices(thisPiece.Faces(ith_face,:),:);
		plot(demoAxes, faceEnds(:,1), faceEnds(:,2), '-', ...
			'Color', wallColors(thisPiece.wallIndex(ith_face),:), 'LineWidth', faceWidth, 'HandleVisibility', 'off');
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
