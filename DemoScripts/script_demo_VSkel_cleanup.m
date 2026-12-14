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
%
% It shows its work in one figure, whose title narrates each step; it
% prints nothing to the Command Window (the clean-up's warnings are
% switched off while it runs, and named in the title instead). The last
% step waits for a key press or click in the figure, or for the figure to
% be closed.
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

% TO-DO:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 3.5; % at least 2 s per step, so each step can be read

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VSkel_polytopeCleanLoops','file')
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
goalText = sprintf('%s: fixing poorly drawn outlines and holes before the skeleton is found', demoLabel);

demoFigure = fcn_INTERNAL_openDemoFigure('script_demo_VSkel_cleanup', goalText);
demoAxes = axes(demoFigure);
hold(demoAxes,'on');
axis(demoAxes,'equal');
grid(demoAxes,'on');
xlabel(demoAxes,'x (m)');
ylabel(demoAxes,'y (m)');
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Goal: see how badly drawn input (dashed) is turned into a clean shape (filled) before the skeleton is found'}, secondsPerStep);

%% The cases, one step each
% Each is one of the library's test shapes, made for one kind of bad
% input. Column 2 says what was wrong, column 3 what the clean-up does.
cleanupCases = {
	'three in a line',              'three extra corners lie on the straight bottom wall',            'they are removed, so a straight wall is one edge';
	'clockwise input',              'the outline was drawn clockwise (it is the only loop)',          'it is turned counter-clockwise';
	'cutaway',                      'the hole crosses the bottom wall',                               'it becomes a notch cut into the outline';
	'cut-through',                  'the hole cuts right through the shape',                          'the shape becomes two pieces';
	'hole outside',                 'the "hole" lies wholly outside the outline',                     'it is ignored';
	'overlapping holes',            'two holes overlap',                                              'they become one hole';
	'hole touching outline, edge',  'the hole''s bottom edge lies on the bottom wall',                'it becomes a notch';
	'hole touching outline, point', 'the hole''s corner touches the bottom wall at one point',        'it becomes a notch'};
for ith_case = 1:size(cleanupCases,1)
	givenLoops = fcn_VSkel_loadTestShape(cleanupCases{ith_case,1});
	[cleanLoops, loopInfo, warningId] = fcn_INTERNAL_cleanQuietly(givenLoops);
	fcn_INTERNAL_clearAxes(demoAxes);
	fcn_INTERNAL_drawCleanLoops(demoAxes, cleanLoops, loopInfo);
	fcn_INTERNAL_drawGivenLoops(demoAxes, givenLoops);
	allPoints = vertcat(givenLoops{:});
	axis(demoAxes, [min(allPoints(:,1))-1 max(allPoints(:,1))+1 min(allPoints(:,2))-1 max(allPoints(:,2))+1]);
	legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal');
	if isempty(warningId)
		warningText = 'no warning';
	else
		warningText = sprintf('warning %s', warningId);
	end
	fcn_INTERNAL_narrate(demoAxes, goalText, ...
		{sprintf('Step %.0f: %s: %s', ith_case, cleanupCases{ith_case,2}, cleanupCases{ith_case,3});
		sprintf('Result: %.0f piece(s), %.0f hole(s), %.0f corners (given: %.0f); %s', max(loopInfo.PieceOfLoop), sum(loopInfo.IsHole), ...
		sum(cellfun(@(oneLoop) size(oneLoop,1)-1, cleanLoops)), sum(cellfun(@(oneLoop) size(oneLoop,1)-1, givenLoops)), warningText)}, ...
		secondsPerStep);
end

%% A loop the clean-up will not guess at
% A loop inside the outline that runs counter-clockwise is neither a hole
% (holes run clockwise) nor a separate shape (it lies inside another), so
% the clean-up stops with an error rather than guess.
wrongLoops = {[0 0; 10 0; 10 6; 0 6; 0 0], [4 2; 6 2; 6 4; 4 4; 4 2]};
fcn_INTERNAL_clearAxes(demoAxes);
fcn_INTERNAL_drawGivenLoops(demoAxes, wrongLoops);
axis(demoAxes, [-1 11 -1 7]);
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal');
try
	fcn_INTERNAL_cleanQuietly(wrongLoops);
	errorText = 'no error (not expected)';
catch cleanupError
	errorText = sprintf('an error, %s', cleanupError.identifier);
end
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{sprintf('Step %.0f: the inner loop runs counter-clockwise: it is neither a hole nor a separate shape', size(cleanupCases,1)+1);
	sprintf('The clean-up does not guess: it stops with %s. Draw the hole clockwise.', errorText)}, ...
	secondsPerStep+1);

%% Several problems at once, then the skeleton
% An L-shaped outline with one hole that crosses its top wall and one that
% is fine. fcn_VSkel_polytopeFindVertexSkeleton runs the clean-up first.
givenLoops = fcn_VSkel_loadTestShape('showcase cleanup');
[cleanLoops, loopInfo, warningId] = fcn_INTERNAL_cleanQuietly(givenLoops);
fcn_INTERNAL_clearAxes(demoAxes);
fcn_INTERNAL_drawCleanLoops(demoAxes, cleanLoops, loopInfo);
fcn_INTERNAL_drawGivenLoops(demoAxes, givenLoops);
axis(demoAxes, [-1 17 -1 13]);
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal');
lastStep = size(cleanupCases,1) + 2;
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{sprintf('Step %.0f: an L-shaped outline; hole A crosses the top wall, hole B lies inside the lower arm', lastStep);
	sprintf('The clean-up made A a notch and kept B as a hole (%s); the skeleton is then found on the clean shape', warningId)}, ...
	secondsPerStep+1);
[cut_distance, vertexSkeleton] = fcn_INTERNAL_skeletonQuietly(givenLoops);
fcn_INTERNAL_clearAxes(demoAxes);
fcn_INTERNAL_drawGivenLoops(demoAxes, givenLoops);
legend(demoAxes, 'off');
fcn_INTERNAL_playAnimation(demoAxes, goalText, ...
	sprintf('Step %.0f: the cleaned shape shrinking (the dashed loops are the input as given)', lastStep), ...
	cut_distance, vertexSkeleton, 12, []);
pause(1);

%% Summary, then wait for the user
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Summary: corners on straight walls are removed and a clockwise outline is turned; holes not wholly inside are cut';
	'out of the outline (notches, splits), dropped, or merged, with the warning VSkel:holeNotInside. Next: the walkway.';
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

%% fcn_INTERNAL_drawGivenLoops
function fcn_INTERNAL_drawGivenLoops(demoAxes, givenLoops)
% The input as given, dashed: the first loop in black, the others (holes)
% lightly filled blue, a colour far from the orange skeleton (Sean, Q039
% A), with each loop's corners as dots
holeColor = [0 0.45 0.74];
for ith_loop = 1:numel(givenLoops)
	thisLoop = givenLoops{ith_loop};
	if 1==ith_loop
		plot(demoAxes, thisLoop(:,1), thisLoop(:,2), '--.', 'Color', [0 0 0], 'LineWidth', 1.5, ...
			'MarkerSize', 14, 'DisplayName', 'Given outline');
	else
		loopHandle = fill(demoAxes, thisLoop(:,1), thisLoop(:,2), holeColor, 'FaceAlpha', 0.25, ...
			'EdgeColor', holeColor, 'LineStyle', '--', 'LineWidth', 1.5, 'DisplayName', 'Given hole(s)');
		plot(demoAxes, thisLoop(:,1), thisLoop(:,2), '.', 'Color', holeColor, 'MarkerSize', 14, 'HandleVisibility', 'off');
		if ith_loop > 2
			set(loopHandle, 'HandleVisibility', 'off');
		end
	end
end
end % Ends fcn_INTERNAL_drawGivenLoops

%% fcn_INTERNAL_drawCleanLoops
function fcn_INTERNAL_drawCleanLoops(demoAxes, cleanLoops, loopInfo)
% The cleaned shape: each piece filled light green with its holes left
% open, its loops drawn solid dark green, its corners as open circles
% (green, so the blue holes of the input stand apart from it)
for ith_piece = 1:max(loopInfo.PieceOfLoop)
	pieceLoops = cleanLoops(loopInfo.PieceOfLoop==ith_piece);
	fillHandle = fcn_INTERNAL_fillLoops(demoAxes, pieceLoops, [0.8 0.92 0.8]);
	if 1==ith_piece
		set(fillHandle, 'HandleVisibility', 'on', 'DisplayName', 'Cleaned shape');
	end
	for ith_loop = 1:numel(pieceLoops)
		plot(demoAxes, pieceLoops{ith_loop}(:,1), pieceLoops{ith_loop}(:,2), '-o', 'Color', [0.1 0.5 0.2], ...
			'LineWidth', 2, 'MarkerSize', 8, 'HandleVisibility', 'off');
	end
end
end % Ends fcn_INTERNAL_drawCleanLoops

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
