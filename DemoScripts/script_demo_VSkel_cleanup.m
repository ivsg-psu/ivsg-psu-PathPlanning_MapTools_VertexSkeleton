%% script_demo_VSkel_cleanup
% Demo: fixing poorly drawn input before the skeleton is found. Real
% outlines and holes are rarely perfect: extra corners on a straight wall,
% an outline drawn clockwise, holes that cross the outline, cut right
% through it, lie outside it, overlap each other, or touch the outline.
% fcn_VSkel_polytopeCleanLoops turns each into a clean shape (and warns
% when it had to change a hole), and fcn_VSkel_polytopeFindVertexSkeleton
% runs it first. One kind of input it will not guess at: a loop inside the
% outline drawn counter-clockwise.
%
% How to run: first run script_demo_VSkel from the repo root (it puts
% this repo's folders on the path), then either choose this demo from its
% menu, or type:
%       script_demo_VSkel_cleanup
% To open it at a given panel (an explanation file names panels), set
% demoStartPanel first, for example:
%       demoStartPanel = 11; script_demo_VSkel_cleanup
%
% It shows its work in one figure of panels, with buttons along the bottom
% to go back and forward, and to play slower or faster
% (fcn_VSkel_demoPanels); the text at the top narrates each panel and gives
% "Panel 3 of 13, step 7 of 52". It prints nothing to the Command Window
% (the clean-up's warnings are switched off while it runs, and named in
% the narration instead). It plays by itself, then waits until the figure
% is closed. Colours: the input as drawn is thin red (with arrows where
% its direction matters); the cleaned shape is light gray with black
% walls; the shape at the present cut blue, the skeleton orange; white is
% everything that is not the shape.
% Explanation: Documents/Documentation_VSkel_DemoExplanation_cleanup.md
%
% This script was written on 2026_12_14 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v1.0 (2026-12-06)

% REVISION HISTORY:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - wrote the demo (VertexSkeleton W019, item 4 of Sean's list)
% - rebuilt on fcn_VSkel_demoPanels in the style of the demo 3 pilot
%   % (W021, W024, D026, D027): panels with back and forward buttons; the
%   % cleaned shape light gray with black walls, the input as drawn in thin
%   % red (holes no longer filled), arrows where direction matters;
%   % collapsed pieces as thick as the walls that made them; shorter pauses
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - no dashed or dotted lines (they look like road stripes):
%   % the input as given is a thin solid red line on wide black walls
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
originalGray = 0.93*[1 1 1];  % the (cleaned) shape's area (Q042 A)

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
goalText = sprintf('%s: fixing poorly drawn outlines and holes before the skeleton is found', demoLabel);

%% The cases, one panel each
% Each is one of the library's test shapes, made for one kind of bad
% input. Column 2 says what was wrong, column 3 what the clean-up does,
% column 4 whether the panel shows the loops' directions (arrows).
cleanupCases = {
	'three in a line',              'three extra corners lie on the straight bottom wall',            'they are removed, so a straight wall is one edge', false;
	'clockwise input',              'the outline was drawn clockwise (it is the only loop; see the arrows)', 'it is turned counter-clockwise',      true;
	'cutaway',                      'the hole crosses the bottom wall',                               'it becomes a notch cut into the outline',          false;
	'cut-through',                  'the hole cuts right through the shape',                          'the shape becomes two pieces',                     false;
	'hole outside',                 'the "hole" lies wholly outside the outline',                     'it is ignored',                                    false;
	'overlapping holes',            'two holes overlap',                                              'they become one hole',                             false;
	'hole touching outline, edge',  'the hole''s bottom edge lies on the bottom wall',                'it becomes a notch',                               false;
	'hole touching outline, point', 'the hole''s corner touches the bottom wall at one point',        'it becomes a notch',                               false};
Ncases = size(cleanupCases,1);
caseData = struct('GivenLoops', {}, 'CleanLoops', {}, 'LoopInfo', {}, 'Lines', {}, 'FlagArrows', {});
for ith_case = 1:Ncases
	givenLoops = fcn_VSkel_loadTestShape(cleanupCases{ith_case,1});
	[cleanLoops, loopInfo, warningId] = fcn_INTERNAL_cleanQuietly(givenLoops);
	if isempty(warningId)
		warningText = 'no warning';
	else
		warningText = sprintf('warning %s', warningId);
	end
	caseData(ith_case).GivenLoops = givenLoops;
	caseData(ith_case).CleanLoops = cleanLoops;
	caseData(ith_case).LoopInfo = loopInfo;
	caseData(ith_case).FlagArrows = cleanupCases{ith_case,4};
	caseData(ith_case).Lines = {sprintf('Step %.0f: %s: %s', ith_case, cleanupCases{ith_case,2}, cleanupCases{ith_case,3});
		sprintf('Result: %.0f piece(s), %.0f hole(s), %.0f corners (given: %.0f); %s', max(loopInfo.PieceOfLoop), sum(loopInfo.IsHole), ...
		sum(cellfun(@(oneLoop) size(oneLoop,1)-1, cleanLoops)), sum(cellfun(@(oneLoop) size(oneLoop,1)-1, givenLoops)), warningText)};
end

%% A loop the clean-up will not guess at
% A loop inside the outline that runs counter-clockwise is neither a hole
% (holes run clockwise) nor a separate shape (it lies inside another), so
% the clean-up stops with an error rather than guess.
wrongLoops = {[0 0; 10 0; 10 6; 0 6; 0 0], [4 2; 6 2; 6 4; 4 4; 4 2]};
try
	fcn_INTERNAL_cleanQuietly(wrongLoops);
	errorText = 'no error (not expected)';
catch cleanupError
	errorText = sprintf('an error, %s', cleanupError.identifier);
end

%% Several problems at once, then the skeleton
% An L-shaped outline with one hole that crosses its top wall and one that
% is fine. fcn_VSkel_polytopeFindVertexSkeleton runs the clean-up first.
showcase = struct(); % fresh: a demo runs in the base workspace, shared with other demos
showcase.GivenLoops = fcn_VSkel_loadTestShape('showcase cleanup');
[showcase.CleanLoops, showcase.LoopInfo, showcaseWarning] = fcn_INTERNAL_cleanQuietly(showcase.GivenLoops);
showcase.FlagArrows = false;
[showcase.Cuts, showcase.Skeleton] = fcn_INTERNAL_skeletonQuietly(showcase.GivenLoops);
[showcase.FrameCuts, showcase.FrameDelays] = fcn_VSkel_animateVertexSkeleton(showcase.Cuts, showcase.Skeleton, ...
	TotalSeconds=secondsPerAnimation, ShortPause=0.8, LongPause=1.7, EndHold=0.3, Nframes=50, FigNum=-1);
showcase.EventLines = fcn_INTERNAL_describeEvents(showcase.Cuts, showcase.Skeleton);

%% The panels
% Each panel: its narration (Lines), its number of steps, how long each
% step shows while playing, and the function that draws it from scratch.
panels = struct('Lines', {}, 'Nsteps', {}, 'Seconds', {}, 'DrawFcn', {});
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Goal: see how badly drawn input (thin red) is turned into a clean shape (light gray, black walls) before the skeleton is found'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawCase(demoAxes, showcase, originalGray));
for ith_case = 1:Ncases
	thisCase = caseData(ith_case);
	panels(end+1) = fcn_INTERNAL_panel(thisCase.Lines, 1, secondsPerPanel+0.5, ...
		@(demoAxes, stepIndex) fcn_INTERNAL_drawCase(demoAxes, thisCase, originalGray)); %#ok<SAGROW>
end
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Step %.0f: the inner loop runs counter-clockwise (see the arrows): it is neither a hole nor a separate shape', Ncases+1);
	sprintf('The clean-up does not guess: it stops with %s. Draw the hole clockwise.', errorText)}, ...
	1, secondsPerPanel+1, @(demoAxes, stepIndex) fcn_INTERNAL_drawWrong(demoAxes, wrongLoops));
lastStep = Ncases + 2;
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Step %.0f: an L-shaped outline; hole A crosses the top wall, hole B lies inside the lower arm', lastStep);
	sprintf('The clean-up made A a notch and kept B as a hole (%s); the skeleton is then found on the clean shape', showcaseWarning)}, ...
	1, secondsPerPanel+1, @(demoAxes, stepIndex) fcn_INTERNAL_drawCase(demoAxes, showcase, originalGray));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Step %.0f: the cleaned shape shrinking (the thin red loops are the input as given)', lastStep)}, ...
	numel(showcase.FrameCuts), showcase.FrameDelays, ...
	@(demoAxes, stepIndex) fcn_INTERNAL_drawFrame(demoAxes, showcase, stepIndex, originalGray));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Summary: corners on straight walls are removed and a clockwise outline is turned; holes not wholly inside are cut';
	'out of the outline (notches, splits), dropped, or merged, with the warning VSkel:holeNotInside. Next: the walkway.'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawFrame(demoAxes, showcase, numel(showcase.FrameCuts), originalGray));

%% Show the panels
% Plays them in order; the buttons along the bottom go back and forward
fcn_VSkel_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VSkel_cleanup', StartPanel=startPanel);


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

%% fcn_INTERNAL_cleanQuietly
function [cleanLoops, loopInfo, warningId] = fcn_INTERNAL_cleanQuietly(givenLoops)
% Runs the clean-up with its two warnings switched off (so nothing is
% printed), and returns the identifier of the warning it gave, if any
% (lastwarn records a warning even when it is not shown). The warnings
% are put back as they were, even if the clean-up stops with an error.
warningState = warning;
restoreWarnings = onCleanup(@() warning(warningState));
warning('off', 'VSkel:holeNotInside');
warning('off', 'VSkel:loopClockwise');
lastwarn('', '');
[cleanLoops, loopInfo] = fcn_VSkel_polytopeCleanLoops(givenLoops);
[~, warningId] = lastwarn;
end % Ends fcn_INTERNAL_cleanQuietly

%% fcn_INTERNAL_skeletonQuietly
function [cut_distance, vertexSkeleton] = fcn_INTERNAL_skeletonQuietly(givenLoops)
% Finds the skeleton (which runs the clean-up first) with the clean-up's
% warnings switched off, and puts them back as they were afterwards
warningState = warning;
restoreWarnings = onCleanup(@() warning(warningState));
warning('off', 'VSkel:holeNotInside');
warning('off', 'VSkel:loopClockwise');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(givenLoops);
end % Ends fcn_INTERNAL_skeletonQuietly

%% fcn_INTERNAL_drawCase
function stepLines = fcn_INTERNAL_drawCase(demoAxes, thisCase, originalGray)
% One case: the cleaned shape (light gray, black walls, corners as open
% circles) under the input as given (thin red)
fcn_INTERNAL_drawCleanLoops(demoAxes, thisCase.CleanLoops, thisCase.LoopInfo, originalGray);
fcn_INTERNAL_drawGivenLoops(demoAxes, thisCase.GivenLoops, thisCase.FlagArrows);
fcn_INTERNAL_setLimits(demoAxes, thisCase.GivenLoops);
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal');
stepLines = {};
end % Ends fcn_INTERNAL_drawCase

%% fcn_INTERNAL_drawWrong
function stepLines = fcn_INTERNAL_drawWrong(demoAxes, wrongLoops)
% The input the clean-up refuses: only the given loops, with arrows
fcn_INTERNAL_drawGivenLoops(demoAxes, wrongLoops, true);
fcn_INTERNAL_setLimits(demoAxes, wrongLoops);
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal');
stepLines = {};
end % Ends fcn_INTERNAL_drawWrong

%% fcn_INTERNAL_drawFrame
function stepLines = fcn_INTERNAL_drawFrame(demoAxes, thisShape, stepIndex, originalGray)
% One frame of the shrinking: the cleaned shape's area light gray, the
% skeleton so far orange, the shape at this cut blue, the cleaned walls
% black, the input as given thin red on top. The step line gives the cut
% and the latest event.
thisCut = thisShape.FrameCuts(stepIndex);
fcn_INTERNAL_fillLoops(demoAxes, thisShape.CleanLoops, originalGray, 'Cleaned shape');
skeletonHandles = fcn_INTERNAL_drawSkeleton(demoAxes, thisShape.Cuts, thisShape.Skeleton, thisCut);
if ~isempty(skeletonHandles)
	set(skeletonHandles(1), 'HandleVisibility', 'on', 'DisplayName', 'Skeleton so far');
end
fcn_INTERNAL_drawShapeAtCut(demoAxes, thisShape.Cuts, thisShape.Skeleton, thisCut);
plot(demoAxes, NaN, NaN, 's', 'MarkerSize', 10, 'MarkerFaceColor', [0.7 0.82 0.95], 'MarkerEdgeColor', [0 0.25 0.6], ...
	'DisplayName', 'Shape at this cut'); % a legend entry for the blue pieces
for ith_loop = 1:numel(thisShape.CleanLoops)
	plot(demoAxes, thisShape.CleanLoops{ith_loop}(:,1), thisShape.CleanLoops{ith_loop}(:,2), '-', 'Color', [0 0 0], ...
		'LineWidth', 4.5, 'HandleVisibility', 'off');
end
fcn_INTERNAL_drawGivenLoops(demoAxes, thisShape.GivenLoops, false);
fcn_INTERNAL_setLimits(demoAxes, thisShape.GivenLoops);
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

%% fcn_INTERNAL_setLimits
function fcn_INTERNAL_setLimits(demoAxes, shapeLoops)
% Equal axes, a grid, and a 1 m margin around the loops
allPoints = vertcat(shapeLoops{:});
axis(demoAxes, 'equal');
axis(demoAxes, [min(allPoints(:,1))-1 max(allPoints(:,1))+1 min(allPoints(:,2))-1 max(allPoints(:,2))+1]);
grid(demoAxes, 'on');
xlabel(demoAxes, 'x (m)');
ylabel(demoAxes, 'y (m)');
end % Ends fcn_INTERNAL_setLimits

%% fcn_INTERNAL_drawGivenLoops
function fcn_INTERNAL_drawGivenLoops(demoAxes, givenLoops, flagArrows)
% The input as given: every loop thin red, not filled, with its corners
% as dots (red marks input as drawn, before any fixing); with flagArrows,
% an arrow along each edge shows the loop's direction
givenColor = [0.8 0 0];
for ith_loop = 1:numel(givenLoops)
	thisLoop = givenLoops{ith_loop};
	loopHandle = plot(demoAxes, thisLoop(:,1), thisLoop(:,2), '.-', 'Color', givenColor, 'LineWidth', 1.25, ...
		'MarkerSize', 14, 'DisplayName', 'Input as given (outline and holes)');
	if ith_loop > 1
		set(loopHandle, 'HandleVisibility', 'off');
	end
	if flagArrows
		fcn_INTERNAL_drawEdgeArrows(demoAxes, thisLoop, givenColor);
	end
end
end % Ends fcn_INTERNAL_drawGivenLoops

%% fcn_INTERNAL_drawEdgeArrows
function fcn_INTERNAL_drawEdgeArrows(demoAxes, thisLoop, arrowColor)
% One arrow per edge, centred on the edge's middle and pointing along the
% loop: a thick shaft and a filled triangular head, sized in meters (up to
% 1.4 m long, but at most 60% of the edge), kept out of the legend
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
xValues = [arrowTails(:,1) headBases(:,1) nan(size(arrowTails,1),1)]';
yValues = [arrowTails(:,2) headBases(:,2) nan(size(arrowTails,1),1)]';
plot(demoAxes, xValues(:), yValues(:), '-', 'Color', arrowColor, 'LineWidth', 3, 'HandleVisibility', 'off');
headX = [arrowTips(:,1) headBases(:,1)+edgeNormals(:,1).*headHalfWidths headBases(:,1)-edgeNormals(:,1).*headHalfWidths]';
headY = [arrowTips(:,2) headBases(:,2)+edgeNormals(:,2).*headHalfWidths headBases(:,2)-edgeNormals(:,2).*headHalfWidths]';
patch(demoAxes, headX, headY, arrowColor, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end % Ends fcn_INTERNAL_drawEdgeArrows

%% fcn_INTERNAL_drawCleanLoops
function fcn_INTERNAL_drawCleanLoops(demoAxes, cleanLoops, loopInfo, originalGray)
% The cleaned shape: each piece filled light gray with its holes left
% white, its loops drawn solid black, its corners as open black circles
for ith_piece = 1:max(loopInfo.PieceOfLoop)
	pieceLoops = cleanLoops(loopInfo.PieceOfLoop==ith_piece);
	fillHandle = fcn_INTERNAL_fillLoops(demoAxes, pieceLoops, originalGray, '');
	if 1==ith_piece
		set(fillHandle, 'HandleVisibility', 'on', 'DisplayName', 'Cleaned shape');
	end
	for ith_loop = 1:numel(pieceLoops)
		loopHandle = plot(demoAxes, pieceLoops{ith_loop}(:,1), pieceLoops{ith_loop}(:,2), '-', 'Color', [0 0 0], ...
			'LineWidth', 4.5, 'HandleVisibility', 'off');
		plot(demoAxes, pieceLoops{ith_loop}(:,1), pieceLoops{ith_loop}(:,2), 'o', 'Color', [0 0 0], ...
			'LineWidth', 1.5, 'MarkerSize', 13, 'HandleVisibility', 'off');
		if 1==ith_piece && 1==ith_loop
			set(loopHandle, 'HandleVisibility', 'on', 'DisplayName', 'Cleaned walls and corners');
		end
	end
end
end % Ends fcn_INTERNAL_drawCleanLoops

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
