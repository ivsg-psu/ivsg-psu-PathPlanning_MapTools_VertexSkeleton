%% script_demo_VSkel_shrinkFromEdges
% Demo: shrink a shape by moving every wall inward at the same speed, with
% fcn_VSkel_polytopeFindVertexSkeleton and fcn_VSkel_polytopeShrinkFromEdges.
% A floor plan with rooms, a corridor and a thin wing shows the pieces
% splitting off and vanishing; a rectangle with a hole shows the hole
% growing until it reaches the outer walls.
%
% How to run: first run script_demo_VSkel from the repo root (it puts
% this repo's folders on the path), then either choose this demo from its
% menu, or type:
%       script_demo_VSkel_shrinkFromEdges
%
% It shows its work in one figure, whose title narrates each step; it
% prints nothing to the Command Window. The last step waits for a key
% press or click in the figure, or for the figure to be closed.
%
% This script was written on 2025_04_29 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v1.0 (2026-12-06)

% REVISION HISTORY:
%
% 2025_04_29 to 2025_10_02 by Sean Brennan, sbrennan@psu.edu
% - Written as the demo section of script_demo_VSkel (see that script's
%   % revision history)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Moved here, unchanged, from script_demo_VSkel when that script moved
%   % to the IVSG template (template release v1.4); later the same day it
%   % called the renamed and rewritten skeleton functions (D007, D010,
%   % D011)
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Rewritten to the template's demo-script rules (VertexSkeleton W007,
%   % D020): one figure whose title narrates the goal, the setup, each step
%   % and a summary, at least 2 s per step, nothing printed. It now shows
%   % the showcase floor plan (several kinds of event in one shape) and the
%   % ring (a hole), both from fcn_VSkel_loadTestShape. The old demo's
%   % checks (a vertical wall stays vertical) were already kept as DEMO
%   % case 10001 of script_test_fcn_VSkel_polytopeShrinkFromEdges

% TO-DO:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 2.5; % at least 2 s per step, so each step can be read

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VSkel_polytopeShrinkFromEdges','file')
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
goalText = sprintf('%s: shrink a shape by moving every wall inward at the same speed', demoLabel);

demoFigure = fcn_INTERNAL_openDemoFigure('script_demo_VSkel_shrinkFromEdges', goalText);
demoAxes = axes(demoFigure);
hold(demoAxes,'on');
axis(demoAxes,'equal');
grid(demoAxes,'on');
xlabel(demoAxes,'x (m)');
ylabel(demoAxes,'y (m)');
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Goal: move every wall inward by the same distance (the cut), and see where the shape goes'}, secondsPerStep);

%% Setup: a floor plan
% A floor plan with two rooms, a corridor, a notch and a thin wing (one of
% the library's test shapes, made to show several kinds of event at once)
floorPlanLoops = fcn_VSkel_loadTestShape('showcase floor plan');
floorPlan = floorPlanLoops{1};
plot(demoAxes, floorPlan(:,1), floorPlan(:,2), 'k-', 'LineWidth', 2, 'DisplayName', 'The floor plan');
axisLimits = [min(floorPlan(:,1)) max(floorPlan(:,1)) min(floorPlan(:,2)) max(floorPlan(:,2))] + [-1 1 -1 1];
axis(demoAxes, axisLimits);
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal');
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Setup: a floor plan with two rooms, a corridor, a notch and a thin wing'}, secondsPerStep);

%% Step 1: the vertex skeleton
% Every corner moves along a straight path until it meets another; these
% paths are the vertex skeleton. It is found once, then reused for any cut.
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(floorPlan);
fcn_INTERNAL_drawSkeleton(demoAxes, cut_distance, vertexSkeleton);
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{sprintf('Step 1: the paths of the corners (the vertex skeleton): the shape changes at %.0f cuts, the last at %.2f m', ...
	numel(cut_distance)-1, cut_distance(end))}, secondsPerStep);

%% Step 2: shrink by several cuts
% fcn_VSkel_polytopeShrinkFromEdges moves every wall in by edge_cut,
% reusing the skeleton found above. When the shape splits, it returns one
% polytope per piece.
floorPolytope.vertices = floorPlan;
% Fill the polytope's other fields from its vertices (the floor plan is
% not convex, so say so)
floorPolytope = fcn_VSkel_fillPolytopeFieldsFromVertices(floorPolytope, IsNonconvex=1);
cutsToShow = [0.3 0.8 1.5 2.5];
cutColors = parula(numel(cutsToShow)+1);
for ith_cut = 1:numel(cutsToShow)
	edge_cut = cutsToShow(ith_cut);
	shrunkPolytopes = fcn_VSkel_polytopeShrinkFromEdges(floorPolytope, edge_cut, ...
		CutDistance=cut_distance, VertexSkeleton=vertexSkeleton);
	for ith_piece = 1:numel(shrunkPolytopes)
		pieceLine = plot(demoAxes, shrunkPolytopes(ith_piece).vertices(:,1), shrunkPolytopes(ith_piece).vertices(:,2), '-', ...
			'Color', cutColors(ith_cut,:), 'LineWidth', 2, 'DisplayName', sprintf('Cut %.1f m', edge_cut));
		if ith_piece > 1
			set(pieceLine, 'HandleVisibility', 'off'); % one legend entry per cut
		end
	end
	fcn_INTERNAL_narrate(demoAxes, goalText, ...
		{sprintf('Step 2: every wall moved in by %.1f m: %.0f piece(s) left', edge_cut, numel(shrunkPolytopes))}, secondsPerStep);
end

%% Step 3: a shape with a hole
% Holes are given as clockwise loops; their walls move into the material,
% so a hole grows, and where it reaches the outer walls the shape splits.
% Clear the floor plan, including the skeleton lines kept out of the legend
% (cla alone would leave lines whose handles are hidden)
delete(allchild(demoAxes));
ringLoops = fcn_VSkel_loadTestShape('ring');
for ith_loop = 1:numel(ringLoops)
	ringLine = plot(demoAxes, ringLoops{ith_loop}(:,1), ringLoops{ith_loop}(:,2), 'k-', 'LineWidth', 2, 'DisplayName', 'A rectangle with a hole');
	if ith_loop > 1
		set(ringLine, 'HandleVisibility', 'off');
	end
end
axis(demoAxes, [-1 11 -1 6]);
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal');
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Step 3: a rectangle with a hole (the hole''s loop runs clockwise)'}, secondsPerStep);

[ringCuts, ringSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(ringLoops);
fcn_INTERNAL_drawSkeleton(demoAxes, ringCuts, ringSkeleton);
ringCutsToShow = [0.25 1];
for ith_cut = 1:numel(ringCutsToShow)
	thisCut = ringCutsToShow(ith_cut);
	numPieces = fcn_INTERNAL_drawShapeAtCut(demoAxes, ringCuts, ringSkeleton, thisCut, cutColors(ith_cut+1,:), sprintf('Cut %.2f m', thisCut));
	if 1==ith_cut
		narration = sprintf('Step 3: cut %.2f m: the hole has grown, the outer walls moved in (%.0f piece)', thisCut, numPieces);
	else
		narration = sprintf('Step 3: cut %.2f m: the hole met the walls at 0.5 m, so the shape split (%.0f pieces with area)', thisCut, numPieces);
	end
	fcn_INTERNAL_narrate(demoAxes, goalText, {narration}, secondsPerStep);
end

%% Summary, then wait for the user
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Summary: the skeleton (dotted paths) tells where every corner goes, so any cut is quick to draw.'; ...
	'Notice: pieces split off where walls meet; holes grow until they reach the walls.'; ...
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

%% fcn_INTERNAL_drawSkeleton
function fcn_INTERNAL_drawSkeleton(demoAxes, cut_distance, vertexSkeleton)
% Draws the path of every corner, depth by depth, as thin dotted lines
for ith_depth = 1:numel(cut_distance)-1
	stepThisDepth = cut_distance(ith_depth+1) - cut_distance(ith_depth);
	for ith_piece = 1:numel(vertexSkeleton(ith_depth).polytope)
		thisPiece = vertexSkeleton(ith_depth).polytope(ith_piece);
		pathEnds = thisPiece.Vertices + thisPiece.vector_direction_of_unit_cut*stepThisDepth;
		for ith_vertex = 1:size(thisPiece.Vertices,1)
			plot(demoAxes, [thisPiece.Vertices(ith_vertex,1) pathEnds(ith_vertex,1)], ...
				[thisPiece.Vertices(ith_vertex,2) pathEnds(ith_vertex,2)], ':', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
		end
	end
end
end % Ends fcn_INTERNAL_drawSkeleton

%% fcn_INTERNAL_drawShapeAtCut
function numPieces = fcn_INTERNAL_drawShapeAtCut(demoAxes, cut_distance, vertexSkeleton, thisCut, lineColor, legendText)
% Draws every loop of every piece at the cut thisCut, and returns how many
% pieces have area (points and line segments are drawn but not counted)
thisDepth = find(cut_distance <= thisCut + 1E-12, 1, 'last');
numPieces = 0;
isFirstLine = true;
for ith_piece = 1:numel(vertexSkeleton(thisDepth).polytope)
	thisPiece = vertexSkeleton(thisDepth).polytope(ith_piece);
	movedVertices = thisPiece.Vertices + thisPiece.vector_direction_of_unit_cut*(thisCut - cut_distance(thisDepth));
	pieceLoops = fcn_VSkel_polytopeLoopsFromFaces(movedVertices, thisPiece.Faces);
	if size(pieceLoops{1},1) > 3
		numPieces = numPieces + 1;
	end
	for ith_loop = 1:numel(pieceLoops)
		loopLine = plot(demoAxes, pieceLoops{ith_loop}(:,1), pieceLoops{ith_loop}(:,2), '-', ...
			'Color', lineColor, 'LineWidth', 2, 'DisplayName', legendText);
		if ~isFirstLine
			set(loopLine, 'HandleVisibility', 'off');
		end
		isFirstLine = false;
	end
end
end % Ends fcn_INTERNAL_drawShapeAtCut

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
