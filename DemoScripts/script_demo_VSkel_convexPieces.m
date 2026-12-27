% script_demo_VSkel_convexPieces.m
% Demo: a non-convex shape cut into convex pieces that touch each other
% (fcn_VSkel_decomposeToConvex), guided by the first step of its vertex
% skeleton only; the many ways one shape can be cut; how much of the
% original skeleton each piece's own skeleton already holds; how the pieces'
% skeletons are put together into the skeleton of the whole shape
% (fcn_VSkel_skeletonOfPieces); and whether that saves time.
%
% How to run: first run script_demo_VSkel from the repo root (it puts
% this repo's folders on the path), then either choose this demo from its
% menu, or type:
%       script_demo_VSkel_convexPieces
% To open it at a given panel (the explanation file names panels), set
% demoStartPanel first, for example:
%       demoStartPanel = 5; script_demo_VSkel_convexPieces
%
% It shows its work in one figure of panels, with buttons along the bottom
% to go back and forward, and to play slower or faster
% (fcn_VSkel_demoPanels). It plays by itself, then waits until the figure is
% closed; then it prints the calls behind it, to copy, in the Command
% Window. Everything is worked out, and timed, as the demo starts.
% Colours: the outline dark; inward corners, their first moves and the cuts
% red; each convex piece in a pale colour of its own; skeletons blue, and the
% library's own skeleton, to compare with, wide and light gray. Where the
% pieces' own skeletons are shown: blue where they are the original's, orange
% where they are not.
% Explanation: Documents/Documentation_VSkel_DemoExplanation_convexPieces.md
%
% This script was written on 2026_12_26 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v1.0 (2026-12-06)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write: menu demo 13, non-convex shapes as convex pieces
%   % (VertexSkeleton W064, D085)
% - each piece's own skeleton, and how much of the original it holds: panel 2
%   % step 2, panel 3 step 4, panel 4 step 2, panel 5 step 3, and the new
%   % panel 7 (T021)

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerPanel = 6;                 % how long a still panel shows while playing
secondsPerStep = 2.5;                % how long each step of a panel with steps shows
roomCounts = [3 6 12 24 48];         % rooms of the maps timed in panel 10

%% Check that this repo is set up
if ~exist('fcn_VSkel_demoPanels','file')
	error('Run script_demo_VSkel first, from the repo root: it puts this repo''s folders on the path.');
end

%% The goal, and where to start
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
goalText = sprintf('%s: non-convex shapes, cut into convex pieces', demoLabel);

%% The shapes, their pieces, and their skeletons
fprintf(1, 'Convex-pieces demo: timing %d maps, both ways (about 10 s)...\n', numel(roomCounts));
ell   = fcn_INTERNAL_solve({[0 0; 6 0; 6 2.5; 3 2.5; 3 6; 0 6; 0 0]});
house = fcn_INTERNAL_solve({[0 0; 5 0; 5 2; 7 2; 7 0.2; 12 0.2; 12 5.2; 7 5.2; 7 3.4; 5 3.4; 5 7; 0 5; 0 0]});
bay   = fcn_INTERNAL_solve({[0 0; 4 0; 5 2.4; 6 0; 11 0; 11 3.6; 8.5 3.6; 8.5 7; 6.8 7; 5.8 4.6; 4.4 7; 0 7; 0 0]});
horse = fcn_INTERNAL_solve(fcn_VSkel_loadTestShape('drawn horse'));
map   = fcn_INTERNAL_solve(fcn_VSkel_loadTestShape('rooms and hallways', Seed=1, NumRooms=8));
timing = fcn_INTERNAL_timeMaps(roomCounts);
styleTexts = {'paths','along the corners'' paths'; 'bisectors','the same directions, one corner at a time'; ...
	'walls','straight on along a wall'; 'pairs','from corner to corner where possible'};

%% The panels
panels = struct('Lines', {}, 'Nsteps', {}, 'Seconds', {}, 'DrawFcn', {});
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 1: an L is not convex, because of one corner that points inward (red). Where to cut it?';
	'Step 2: that corner''s first move, as the walls move in. Step 3: carried straight on, it cuts the L into two'}, ...
	3, secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawFirstCut(demoAxes, ell, stepIndex));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 2: the skeleton (blue) starts along the same line at the inward corner; its first step is enough to cut';
	'Step 2: each piece''s own skeleton: blue where it is the original''s (gray), orange where it is not'}, ...
	2, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawCutsOnSkeleton(demoAxes, ell, stepIndex));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 3: a shape with four inward corners. Step 1: their first moves. Step 2: each runs on to a wall,';
	'or to where another corner''s cut got there first. Step 3: every piece is convex. Step 4: their own skeletons'}, ...
	4, secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawFirstCut(demoAxes, house, stepIndex));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 4: there is not one right way to cut. Step 1: the same shape, cut in four ways, all of them valid';
	'Step 2: the pieces'' own skeletons, blue as the original''s (gray), orange not. Which cut matches the most?'}, ...
	2, secondsPerPanel+1, @(demoAxes, stepIndex) fcn_INTERNAL_drawStyles(demoAxes, bay, styleTexts, stepIndex));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Panel 5: a complicated shape: a horse, %d walls. One call each: fcn_VSkel_decomposeToConvex', numel(horse.FirstStep.Length));
	'Step 2: from corner to corner gives the fewest pieces, much like the parts of a horse. Step 3: their skeletons'}, ...
	3, secondsPerPanel/2, @(demoAxes, stepIndex) fcn_INTERNAL_drawPiecesOf(demoAxes, horse, fcn_INTERNAL_pick(stepIndex,{'paths','pairs','pairs'}), stepIndex==3));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Panel 6: a long map, %d walls. The pieces come out as rooms and hallways, each touching the next', numel(map.FirstStep.Length));
	'Can the skeleton now be found in each piece separately, and the results combined?'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawMap(demoAxes, map));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 7: which paths may be kept? Those between two real walls (blue): in every shape tried, the original''s';
	'Shaded: where a cut moved in before any wall. The skeleton there must be found again: panels 8 and 9'}, ...
	1, secondsPerPanel+2, @(demoAxes, stepIndex) fcn_INTERNAL_drawKept(demoAxes, bay, horse));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 8, simple shapes: a cut is no wall, so now it stays, and each piece uses only its own walls (blue)';
	'The library''s skeleton of the whole shape is under it, wide and gray: the two agree'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawGlueSimple(demoAxes, ell, house));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 9: on the horse, a piece''s own walls are not enough (left): a wall can sweep across a cut';
	'Right: each piece also counts the walls outside it that can reach in. Now it agrees everywhere'}, ...
	1, secondsPerPanel+2, @(demoAxes, stepIndex) fcn_INTERNAL_drawGlueHorse(demoAxes, horse));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Panel 10: does it save time? On long maps, yes: with %d corners, %.0f times faster than all at once', timing.Ncorners(end), timing.SecondsWhole(end)/timing.SecondsPieces(end));
	sprintf('Right, the reason: however long the map, only about %.0f walls can reach into a piece', timing.WallsPerPiece(end))}, ...
	1, secondsPerPanel+1, @(demoAxes, stepIndex) fcn_INTERNAL_drawTimes(demoAxes, timing));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Summary: inward corners say where to cut; the pieces give the whole skeleton, and faster on large shapes';
	'The next demo uses the same idea for one single cut'}, ...
	1, secondsPerPanel+4, @(demoAxes, stepIndex) fcn_INTERNAL_drawSummary(demoAxes, ell, bay, horse, timing));

%% Show the panels
fcn_VSkel_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VSkel_convexPieces', StartPanel=startPanel);

%% After the demo: the calls behind it, to copy
fcn_INTERNAL_printCalls();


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

%% fcn_INTERNAL_colors
function colors = fcn_INTERNAL_colors()
% The colours every panel uses, in one place
colors.Floor    = 0.94*[1 1 1];
colors.Outline  = 0.25*[1 1 1];
colors.Cut      = [0.88 0.08 0.12];
colors.Skeleton = [0.05 0.35 0.90];
colors.Library  = 0.72*[1 1 1];
colors.Differs  = [0.95 0.45 0.00];
colors.Zone     = [1.00 0.84 0.66];
colors.Pieces   = [0.99 0.87 0.62; 0.78 0.90 0.72; 0.76 0.87 0.98; 0.95 0.80 0.90; 0.86 0.82 0.96; 0.72 0.92 0.90; 0.98 0.80 0.70; 0.90 0.92 0.65];
end % Ends fcn_INTERNAL_colors

%% fcn_INTERNAL_pick
function item = fcn_INTERNAL_pick(index, list)
% One item of a list (an anonymous function cannot index a list it makes)
item = list{index};
end % Ends fcn_INTERNAL_pick

%% fcn_INTERNAL_solve
function shape = fcn_INTERNAL_solve(loops)
% A shape with its first step, its pieces in every style, the library's
% skeleton, and the skeleton from the pieces, glued in two ways
shape.Loops = loops;
shape.FirstStep = fcn_VSkel_findFirstStep(loops);
for cutStyle = {'paths','bisectors','walls','pairs'}
	shape.(cutStyle{1}) = fcn_VSkel_decomposeToConvex(loops, CutStyle=cutStyle{1});
end
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
shape.LibraryPaths = fcn_INTERNAL_libraryPaths(cut_distance, vertexSkeleton);
for cutStyle = {'paths','bisectors','walls','pairs'}
	shape.Own.(cutStyle{1}) = fcn_INTERNAL_matchPieces(shape.(cutStyle{1}), shape.LibraryPaths);
end
ownWalls = fcn_VSkel_skeletonOfPieces(shape.paths, GlueStyle='walls');
allWalls = fcn_VSkel_skeletonOfPieces(shape.paths, GlueStyle='reach');
shape.PathsOwnWalls = [ownWalls.Start ownWalls.End];
shape.PathsAllWalls = [allWalls.Start allWalls.End];
end % Ends fcn_INTERNAL_solve

%% fcn_INTERNAL_matchPieces
function own = fcn_INTERNAL_matchPieces(decomposition, libraryPaths)
% Each piece's own skeleton, its cuts moving in like walls, compared with the
% original's. Same and Extra are the parts on the original and off it; Kept
% the parts between two real walls, and KeptWrong what of those is not the
% original's. The shares are lengths, as part of the original's length
tolerance = 1E-7*decomposition.FirstStep.Size;
ownSkeletons = fcn_VSkel_skeletonOfPieces(decomposition, GlueStyle='separate');
ownPaths = fcn_INTERNAL_withoutRepeats([ownSkeletons.Start ownSkeletons.End], tolerance);
isKept = all(ownSkeletons.Walls>0, 2);
own.Kept = [ownSkeletons.Start(isKept,:) ownSkeletons.End(isKept,:)];
original = fcn_INTERNAL_withoutRepeats(libraryPaths, tolerance);
[own.Same, own.Extra] = fcn_INTERNAL_splitPaths(ownPaths, original, tolerance);
[~, own.KeptWrong] = fcn_INTERNAL_splitPaths(own.Kept, original, tolerance);
totalLength = @(paths) sum(vecnorm(paths(:,3:4) - paths(:,1:2),2,2));
own.SameShare  = totalLength(fcn_INTERNAL_splitPaths(original, ownPaths, tolerance))/totalLength(original);
own.KeptShare  = totalLength(fcn_INTERNAL_splitPaths(original, own.Kept, tolerance))/totalLength(original);
own.ExtraShare = totalLength(own.Extra)/totalLength(original);
end % Ends fcn_INTERNAL_matchPieces

%% fcn_INTERNAL_splitPaths
function [same, different] = fcn_INTERNAL_splitPaths(paths, otherPaths, tolerance)
% The parts of these paths that lie on the other paths, and the parts that do
% not. Paths that only cross do not count as the same
same = zeros(0,4);
different = zeros(0,4);
for ith_path = 1:size(paths,1)
	pathStart = paths(ith_path,1:2);
	pathLength = norm(paths(ith_path,3:4) - pathStart);
	if pathLength <= 10*tolerance
		continue
	end
	direction = (paths(ith_path,3:4) - pathStart)/pathLength;
	sideways = [-direction(2) direction(1)];
	offLine = max(abs([(otherPaths(:,1:2) - pathStart)*sideways' (otherPaths(:,3:4) - pathStart)*sideways']),[],2);
	along = sort([(otherPaths(:,1:2) - pathStart)*direction' (otherPaths(:,3:4) - pathStart)*direction'],2);
	isOnLine = offLine <= tolerance & diff(along,1,2) > 10*tolerance & along(:,2) > 0 & along(:,1) < pathLength;
	covered = [sortrows(along(isOnLine,:)); pathLength pathLength];
	doneUpTo = 0;
	for ith_part = 1:size(covered,1)
		partStart = max(doneUpTo, covered(ith_part,1));
		partEnd = min(pathLength, covered(ith_part,2));
		if partStart - doneUpTo > 10*tolerance
			different(end+1,:) = [pathStart+doneUpTo*direction pathStart+partStart*direction]; %#ok<AGROW>
		end
		if partEnd > partStart
			same(end+1,:) = [pathStart+partStart*direction pathStart+partEnd*direction]; %#ok<AGROW>
		end
		doneUpTo = max(doneUpTo, partEnd);
	end
end
end % Ends fcn_INTERNAL_splitPaths

%% fcn_INTERNAL_withoutRepeats
function uniquePaths = fcn_INTERNAL_withoutRepeats(paths, tolerance)
% The paths with every stretch counted once: two pieces can both have a path
% that lies on the cut between them
uniquePaths = zeros(0,4);
for ith_path = 1:size(paths,1)
	[~, newParts] = fcn_INTERNAL_splitPaths(paths(ith_path,:), uniquePaths, tolerance);
	uniquePaths = [uniquePaths; newParts]; %#ok<AGROW>
end
end % Ends fcn_INTERNAL_withoutRepeats

%% fcn_INTERNAL_libraryPaths
function paths = fcn_INTERNAL_libraryPaths(cut_distance, vertexSkeleton)
% The library's skeleton as rows of [x1 y1 x2 y2]. It keeps a point in the
% middle of a straight wall where a part broke off; that point is no corner,
% and its path is left out
paths = zeros(0,4);
for ith_depth = 1:numel(cut_distance)-1
	thisStep = cut_distance(ith_depth+1) - cut_distance(ith_depth);
	for thisPolytope = vertexSkeleton(ith_depth).polytope(:)'
		vertices = thisPolytope.Vertices;
		moves = thisPolytope.vector_direction_of_unit_cut;
		faces = thisPolytope.Faces;
		middles = vertices + 0.5*thisStep*moves;
		keep = vecnorm(moves,2,2) > 0;
		for ith_vertex = 1:size(vertices,1)*(size(vertices,1)>2)
			before = faces(faces(:,2)==ith_vertex,1);
			after  = faces(faces(:,1)==ith_vertex,2);
			if isscalar(before) && isscalar(after)
				stepIn  = middles(ith_vertex,:) - middles(before,:);
				stepOut = middles(after,:) - middles(ith_vertex,:);
				isStraight = abs(stepIn(1)*stepOut(2) - stepIn(2)*stepOut(1)) < 1E-9*norm(stepIn)*norm(stepOut) && stepIn*stepOut' > 0;
				keep(ith_vertex) = keep(ith_vertex) && ~isStraight;
			end
		end
		paths = [paths; vertices(keep,:) vertices(keep,:)+thisStep*moves(keep,:)]; %#ok<AGROW>
	end
end
end % Ends fcn_INTERNAL_libraryPaths

%% fcn_INTERNAL_timeMaps
function timing = fcn_INTERNAL_timeMaps(roomCounts)
% Maps of more and more rooms: the time of the skeleton found all at once,
% and of cutting into pieces and finding it in each; whether both agree; and
% how many walls a piece has to count
for ith_map = numel(roomCounts):-1:1
	loops = fcn_VSkel_loadTestShape('rooms and hallways', Seed=1, NumRooms=roomCounts(ith_map));
	Nruns = 1 + 2*(roomCounts(ith_map)<20);
	seconds = zeros(Nruns,2);
	for ith_run = 1:Nruns
		startTime = tic;
		[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
		seconds(ith_run,1) = toc(startTime);
		startTime = tic;
		skeletonPaths = fcn_VSkel_skeletonOfPieces(fcn_VSkel_decomposeToConvex(loops, FigNum=-1), FigNum=-1);
		seconds(ith_run,2) = toc(startTime);
	end
	timing.Ncorners(ith_map) = size(loops{1},1) - 1;
	timing.SecondsWhole(ith_map) = min(seconds(:,1));
	timing.SecondsPieces(ith_map) = min(seconds(:,2));
	timing.WallsPerPiece(ith_map) = mean(skeletonPaths.NwallsOfPiece);
	timing.Difference(ith_map) = fcn_INTERNAL_farthest([skeletonPaths.Start skeletonPaths.End], fcn_INTERNAL_libraryPaths(cut_distance, vertexSkeleton));
end
end % Ends fcn_INTERNAL_timeMaps

%% fcn_INTERNAL_distances
function distance = fcn_INTERNAL_distances(points, paths)
% How far each point is from the nearest of these paths
distance = inf(size(points,1),1);
for ith_path = 1:size(paths,1)
	pathStep = paths(ith_path,3:4) - paths(ith_path,1:2);
	share = (points - paths(ith_path,1:2))*pathStep'/max(pathStep*pathStep', realmin);
	share = max(0, min(1, share));
	distance = min(distance, vecnorm(points - paths(ith_path,1:2) - share.*pathStep,2,2));
end
end % Ends fcn_INTERNAL_distances

%% fcn_INTERNAL_farthest
function distance = fcn_INTERNAL_farthest(paths, otherPaths)
% The farthest that the middle of any path, of either skeleton, lies from the
% other skeleton
middles = @(rows) 0.5*(rows(:,1:2) + rows(:,3:4));
distance = max([fcn_INTERNAL_distances(middles(paths), otherPaths); fcn_INTERNAL_distances(middles(otherPaths), paths)]);
end % Ends fcn_INTERNAL_farthest

%% fcn_INTERNAL_plotSegments
function fcn_INTERNAL_plotSegments(anyAxes, segments, lineColor, lineWidth)
% Segments, [x1 y1 x2 y2] per row, as one line with gaps
gaps = nan(size(segments,1),1);
xValues = [segments(:,[1 3]) gaps]';
yValues = [segments(:,[2 4]) gaps]';
plot(anyAxes, xValues(:), yValues(:), '-', 'Color', lineColor, 'LineWidth', lineWidth);
end % Ends fcn_INTERNAL_plotSegments

%% fcn_INTERNAL_plotOutline
function fcn_INTERNAL_plotOutline(anyAxes, shape, lineWidth)
% The outline of the shape
colors = fcn_INTERNAL_colors();
for ith_loop = 1:numel(shape.Loops)
	plot(anyAxes, shape.Loops{ith_loop}(:,1), shape.Loops{ith_loop}(:,2), '-', 'Color', colors.Outline, 'LineWidth', lineWidth);
end
end % Ends fcn_INTERNAL_plotOutline

%% fcn_INTERNAL_plotPieces
function fcn_INTERNAL_plotPieces(anyAxes, shape, cutStyle, lineWidth)
% The convex pieces in pale colours, neighbours never alike, with the cuts
% red and the outline dark
colors = fcn_INTERNAL_colors();
pieces = shape.(cutStyle).Pieces;
colorNumber = zeros(numel(pieces),1);
for ith_piece = 1:numel(pieces)
	taken = colorNumber(pieces(ith_piece).Neighbors);
	choices = setdiff(1:size(colors.Pieces,1), taken);
	colorNumber(ith_piece) = choices(1 + mod(ith_piece-1, min(4,numel(choices))));
	fill(anyAxes, pieces(ith_piece).Vertices(:,1), pieces(ith_piece).Vertices(:,2), colors.Pieces(colorNumber(ith_piece),:), 'EdgeColor', 'none');
end
fcn_INTERNAL_plotSegments(anyAxes, shape.(cutStyle).Cuts, colors.Cut, lineWidth);
fcn_INTERNAL_plotOutline(anyAxes, shape, lineWidth);
end % Ends fcn_INTERNAL_plotPieces

%% fcn_INTERNAL_plotOwn
function fcn_INTERNAL_plotOwn(anyAxes, shape, cutStyle, widths)
% The pieces with their own skeletons, on the original's in wide light gray:
% blue where the two are the same, orange where they are not
colors = fcn_INTERNAL_colors();
fcn_INTERNAL_plotPieces(anyAxes, shape, cutStyle, widths(1));
fcn_INTERNAL_plotSegments(anyAxes, shape.LibraryPaths, colors.Library, widths(2));
fcn_INTERNAL_plotSegments(anyAxes, shape.Own.(cutStyle).Extra, colors.Differs, widths(3));
fcn_INTERNAL_plotSegments(anyAxes, shape.Own.(cutStyle).Same, colors.Skeleton, widths(3));
end % Ends fcn_INTERNAL_plotOwn

%% fcn_INTERNAL_ownText
function sentence = fcn_INTERNAL_ownText(own)
% How much of the original the pieces' own skeletons hold, in words
sentence = sprintf('%.0f%% of the original found (blue); %.0f%% extra (orange)', 100*own.SameShare, 100*own.ExtraShare);
end % Ends fcn_INTERNAL_ownText

%% fcn_INTERNAL_cutZones
function zones = fcn_INTERNAL_cutZones(decomposition)
% The parts of the pieces that a cut edge, moving in like a wall, reaches
% before any wall of the piece does: one polygon per cut edge
zones = {};
for thisPiece = decomposition.Pieces(:)'
	vertices = thisPiece.Vertices;
	edgeSteps = diff(vertices,1,1);
	edgeSteps = edgeSteps./vecnorm(edgeSteps,2,2);
	normals = [-edgeSteps(:,2) edgeSteps(:,1)];
	offsets = sum(vertices(1:end-1,:).*normals,2);
	for ith_edge = find(thisPiece.EdgeWall(:)'==0)
		zone = vertices(1:end-1,:);
		for jth_edge = setdiff(1:numel(offsets), ith_edge)
			% Keep the side where the cut edge is nearer than this edge
			nearer = (zone*normals(jth_edge,:)' - offsets(jth_edge)) - (zone*normals(ith_edge,:)' - offsets(ith_edge));
			clipped = zeros(0,2);
			for ith_corner = 1:size(zone,1)
				next = 1 + mod(ith_corner, size(zone,1));
				if nearer(ith_corner) >= 0
					clipped(end+1,:) = zone(ith_corner,:); %#ok<AGROW>
				end
				if nearer(ith_corner)*nearer(next) < 0
					share = nearer(ith_corner)/(nearer(ith_corner) - nearer(next));
					clipped(end+1,:) = zone(ith_corner,:) + share*(zone(next,:) - zone(ith_corner,:)); %#ok<AGROW>
				end
			end
			zone = clipped;
		end
		if size(zone,1) > 2
			zones{end+1} = zone; %#ok<AGROW>
		end
	end
end
end % Ends fcn_INTERNAL_cutZones

%% fcn_INTERNAL_viewOf
function viewLimits = fcn_INTERNAL_viewOf(shape)
% [xmin xmax ymin ymax] round a shape, with a little room
allPoints = vertcat(shape.Loops{:});
lowest = min(allPoints);
highest = max(allPoints);
margin = 0.05*max(highest - lowest);
viewLimits = [lowest(1)-margin highest(1)+margin lowest(2)-margin highest(2)+margin];
end % Ends fcn_INTERNAL_viewOf

%% fcn_INTERNAL_finishMain
function fcn_INTERNAL_finishMain(demoAxes, shape)
% The view and labels of a panel that uses the main axes
demoAxes.Toolbar.Visible = 'on'; % the tiles of the other panels turn it off
axis(demoAxes, 'equal');
axis(demoAxes, fcn_INTERNAL_viewOf(shape));
xlabel(demoAxes, 'x (m)');
ylabel(demoAxes, 'y (m)');
end % Ends fcn_INTERNAL_finishMain

%% fcn_INTERNAL_plotFirstMoves
function fcn_INTERNAL_plotFirstMoves(anyAxes, shape, moveLength, widths)
% The inward corners as red dots, with their first moves as arrows
colors = fcn_INTERNAL_colors();
isInward = shape.FirstStep.IsInward;
corners = shape.FirstStep.End(isInward,:);
moves = shape.FirstStep.CornerVelocity(isInward,:);
moves = moveLength*moves./vecnorm(moves,2,2);
if moveLength > 0
	quiver(anyAxes, corners(:,1), corners(:,2), moves(:,1), moves(:,2), 'off', 'Color', colors.Cut, 'LineWidth', widths(1), 'MaxHeadSize', 0.8);
end
plot(anyAxes, corners(:,1), corners(:,2), '.', 'Color', colors.Cut, 'MarkerSize', widths(2));
end % Ends fcn_INTERNAL_plotFirstMoves

%% fcn_INTERNAL_drawFirstCut
function stepLines = fcn_INTERNAL_drawFirstCut(demoAxes, shape, stepIndex)
% From inward corners to pieces, in three steps. The L starts with its corner
% alone; the shape with more corners shows their moves at once
isSingle = nnz(shape.FirstStep.IsInward)==1;
colors = fcn_INTERNAL_colors();
if stepIndex==3
	fcn_INTERNAL_plotPieces(demoAxes, shape, 'paths', 3);
elseif stepIndex==4
	fcn_INTERNAL_plotOwn(demoAxes, shape, 'paths', [2 10 3]);
else
	fill(demoAxes, shape.Loops{1}(:,1), shape.Loops{1}(:,2), colors.Floor, 'EdgeColor', 'none');
	fcn_INTERNAL_plotOutline(demoAxes, shape, 3);
	if stepIndex==2 && ~isSingle
		fcn_INTERNAL_plotSegments(demoAxes, shape.paths.Cuts, colors.Cut, 3);
	end
end
moveLength = 1.2*(stepIndex==2 || (stepIndex==1 && ~isSingle));
fcn_INTERNAL_plotFirstMoves(demoAxes, shape, moveLength, [3.5 36]);
fcn_INTERNAL_finishMain(demoAxes, shape);
stepLines = {};
if stepIndex==3
	stepLines = {sprintf('inward corners: %d; convex pieces: %d', nnz(shape.FirstStep.IsInward), numel(shape.paths.Pieces))};
elseif stepIndex==4
	stepLines = {fcn_INTERNAL_ownText(shape.Own.paths)};
end
end % Ends fcn_INTERNAL_drawFirstCut

%% fcn_INTERNAL_drawCutsOnSkeleton
function stepLines = fcn_INTERNAL_drawCutsOnSkeleton(demoAxes, shape, stepIndex)
% The cut beside the skeleton of the whole shape, then the skeleton each
% piece has by itself
colors = fcn_INTERNAL_colors();
if stepIndex==1
	fcn_INTERNAL_plotPieces(demoAxes, shape, 'paths', 6);
	fcn_INTERNAL_plotSegments(demoAxes, shape.LibraryPaths, colors.Skeleton, 2.5);
	stepLines = {};
else
	fcn_INTERNAL_plotOwn(demoAxes, shape, 'paths', [3 10 3]);
	stepLines = {fcn_INTERNAL_ownText(shape.Own.paths)};
end
fcn_INTERNAL_plotFirstMoves(demoAxes, shape, 0, [3 36]);
fcn_INTERNAL_finishMain(demoAxes, shape);
end % Ends fcn_INTERNAL_drawCutsOnSkeleton

%% fcn_INTERNAL_drawStyles
function stepLines = fcn_INTERNAL_drawStyles(demoAxes, shape, styleTexts, stepIndex)
% One shape in the four styles: the pieces, then their own skeletons
[demoFigure, slotOf] = fcn_INTERNAL_slots(demoAxes, 40);
for ith_style = 1:4
	tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(ith_style));
	thisStyle = styleTexts{ith_style,1};
	evidence = styleTexts{ith_style,2};
	if stepIndex==1
		fcn_INTERNAL_plotPieces(tileAxes, shape, thisStyle, 2.25);
		fcn_INTERNAL_plotFirstMoves(tileAxes, shape, 0, [2 18]);
	else
		fcn_INTERNAL_plotOwn(tileAxes, shape, thisStyle, [1.25 7 2.25]);
		evidence = fcn_INTERNAL_ownText(shape.Own.(thisStyle));
	end
	fcn_INTERNAL_tileView(tileAxes, fcn_INTERNAL_viewOf(shape));
	fcn_INTERNAL_tileTitle(tileAxes, sprintf('CutStyle=''%s'': %d pieces', thisStyle, numel(shape.(thisStyle).Pieces)), evidence);
end
stepLines = {};
if stepIndex==2
	allShares = cellfun(@(thisStyle) shape.Own.(thisStyle).SameShare, styleTexts(:,1));
	[~, bestStyle] = max(allShares);
	bestStyle = styleTexts{bestStyle,1};
	stepLines = {sprintf('Here ''%s'' matches the most.', bestStyle)};
	if ~isempty(shape.Own.(bestStyle).KeptWrong) && isempty(shape.Own.paths.KeptWrong)
		stepLines = {sprintf('Here ''%s'' matches the most, but some of its paths between real walls are wrong; ''paths'' avoids that (panel 7)', bestStyle)};
	end
end
end % Ends fcn_INTERNAL_drawStyles

%% fcn_INTERNAL_drawPiecesOf
function stepLines = fcn_INTERNAL_drawPiecesOf(demoAxes, shape, cutStyle, withSkeletons)
% One shape in one style, in the main axes, and if asked for with the
% skeleton each piece has by itself
if withSkeletons
	fcn_INTERNAL_plotOwn(demoAxes, shape, cutStyle, [1.25 5 1.75]);
	stepLines = {['Each piece by itself: ' fcn_INTERNAL_ownText(shape.Own.(cutStyle))]};
else
	fcn_INTERNAL_plotPieces(demoAxes, shape, cutStyle, 2);
	stepLines = {sprintf('CutStyle=''%s'': %d inward corners, %d convex pieces', cutStyle, nnz(shape.FirstStep.IsInward), numel(shape.(cutStyle).Pieces))};
end
fcn_INTERNAL_finishMain(demoAxes, shape);
end % Ends fcn_INTERNAL_drawPiecesOf

%% fcn_INTERNAL_drawMap
function stepLines = fcn_INTERNAL_drawMap(demoAxes, map)
% The map's pieces: whole in a strip on top, and its left half below
[demoFigure, ~, areaBox] = fcn_INTERNAL_slots(demoAxes, 0);
stripHeight = 0.26*areaBox(4);
wholeAxes  = fcn_INTERNAL_tileAxes(demoFigure, [areaBox(1) areaBox(2)+areaBox(4)-stripHeight areaBox(3) stripHeight-10]);
detailAxes = fcn_INTERNAL_tileAxes(demoFigure, [areaBox(1) areaBox(2)+8 areaBox(3) areaBox(4)-stripHeight-14]);
fcn_INTERNAL_plotPieces(wholeAxes, map, 'pairs', 1);
fcn_INTERNAL_plotPieces(detailAxes, map, 'pairs', 2);
viewLimits = fcn_INTERNAL_viewOf(map);
fcn_INTERNAL_tileView(wholeAxes, [viewLimits(1:2) min(map.Loops{1}(:,2))-1 max(map.Loops{1}(:,2))+1]);
fcn_INTERNAL_tileView(detailAxes, [22 68 min(map.Loops{1}(:,2))-1 max(map.Loops{1}(:,2))+1]);
stepLines = {sprintf('CutStyle=''pairs'': %d convex pieces', numel(map.pairs.Pieces))};
end % Ends fcn_INTERNAL_drawMap

%% fcn_INTERNAL_drawKept
function stepLines = fcn_INTERNAL_drawKept(demoAxes, firstShape, secondShape)
% Two shapes with the paths that may be kept, those between two real walls,
% and the parts where the skeleton must be found again shaded
colors = fcn_INTERNAL_colors();
[demoFigure, ~, areaBox] = fcn_INTERNAL_slots(demoAxes, 0);
halfWidth = areaBox(3)/2;
shapes = {firstShape, secondShape};
names = {'Four pieces', 'The horse'};
for ith_shape = 1:2
	tileAxes = fcn_INTERNAL_tileAxes(demoFigure, [areaBox(1)+(ith_shape-1)*halfWidth+6 areaBox(2)+10 halfWidth-12 areaBox(4)-65]);
	thisShape = shapes{ith_shape};
	for thisZone = fcn_INTERNAL_cutZones(thisShape.paths)
		fill(tileAxes, thisZone{1}(:,1), thisZone{1}(:,2), colors.Zone, 'EdgeColor', 'none');
	end
	fcn_INTERNAL_plotSegments(tileAxes, thisShape.LibraryPaths, colors.Library, 6/ith_shape);
	fcn_INTERNAL_plotSegments(tileAxes, thisShape.Own.paths.Kept, colors.Skeleton, 2.25);
	fcn_INTERNAL_plotSegments(tileAxes, thisShape.paths.Cuts, colors.Cut, 1.25);
	fcn_INTERNAL_plotOutline(tileAxes, thisShape, 1.75);
	fcn_INTERNAL_tileView(tileAxes, fcn_INTERNAL_viewOf(thisShape));
	if isempty(thisShape.Own.paths.KeptWrong)
		evidence = sprintf('kept: %.0f%% of the original, all of it right', 100*thisShape.Own.paths.KeptShare);
	else
		evidence = sprintf('kept: %.0f%% of the original, but not all kept paths are right', 100*thisShape.Own.paths.KeptShare);
	end
	fcn_INTERNAL_tileTitle(tileAxes, sprintf('%s, cut along the corners'' paths', names{ith_shape}), evidence);
end
stepLines = {};
end % Ends fcn_INTERNAL_drawKept

%% fcn_INTERNAL_plotGlued
function fcn_INTERNAL_plotGlued(anyAxes, shape, paths, widths)
% The pieces, the library's skeleton wide and gray, and these paths on top
colors = fcn_INTERNAL_colors();
fcn_INTERNAL_plotPieces(anyAxes, shape, 'paths', 1.25);
fcn_INTERNAL_plotSegments(anyAxes, shape.LibraryPaths, colors.Library, widths(1));
fcn_INTERNAL_plotSegments(anyAxes, paths, colors.Skeleton, widths(2));
fcn_INTERNAL_tileView(anyAxes, fcn_INTERNAL_viewOf(shape));
end % Ends fcn_INTERNAL_plotGlued

%% fcn_INTERNAL_differenceText
function sentence = fcn_INTERNAL_differenceText(shape, paths)
% How far these paths lie from the library's skeleton, in words
allPoints = vertcat(shape.Loops{:});
difference = fcn_INTERNAL_farthest(paths, shape.LibraryPaths)/max(max(allPoints) - min(allPoints));
if difference < 1E-9
	sentence = 'the same as the library''s skeleton, to rounding';
else
	sentence = sprintf('up to %.0f%% of the shape''s size off the library''s skeleton', 100*difference);
end
end % Ends fcn_INTERNAL_differenceText

%% fcn_INTERNAL_drawGlueSimple
function stepLines = fcn_INTERNAL_drawGlueSimple(demoAxes, firstShape, secondShape)
% Two simple shapes, each piece with its own walls only
[demoFigure, ~, areaBox] = fcn_INTERNAL_slots(demoAxes, 0);
halfWidth = areaBox(3)/2;
shapes = {firstShape, secondShape};
names = {'Two pieces', 'More pieces'};
for ith_shape = 1:2
	tileAxes = fcn_INTERNAL_tileAxes(demoFigure, [areaBox(1)+(ith_shape-1)*halfWidth+6 areaBox(2)+10 halfWidth-12 areaBox(4)-65]);
	fcn_INTERNAL_plotGlued(tileAxes, shapes{ith_shape}, shapes{ith_shape}.PathsOwnWalls, [8 2.25]);
	fcn_INTERNAL_tileTitle(tileAxes, names{ith_shape}, fcn_INTERNAL_differenceText(shapes{ith_shape}, shapes{ith_shape}.PathsOwnWalls));
end
stepLines = {};
end % Ends fcn_INTERNAL_drawGlueSimple

%% fcn_INTERNAL_drawGlueHorse
function stepLines = fcn_INTERNAL_drawGlueHorse(demoAxes, horse)
% The horse, with each piece's own walls, and with every wall that can reach
[demoFigure, ~, areaBox] = fcn_INTERNAL_slots(demoAxes, 0);
halfWidth = areaBox(3)/2;
gluedPaths = {horse.PathsOwnWalls, horse.PathsAllWalls};
names = {'Only the piece''s own walls (GlueStyle=''walls'')', 'Every wall that can reach in (GlueStyle=''reach'')'};
for ith_way = 1:2
	tileAxes = fcn_INTERNAL_tileAxes(demoFigure, [areaBox(1)+(ith_way-1)*halfWidth+6 areaBox(2)+10 halfWidth-12 areaBox(4)-65]);
	fcn_INTERNAL_plotGlued(tileAxes, horse, gluedPaths{ith_way}, [5 1.5]);
	fcn_INTERNAL_tileTitle(tileAxes, names{ith_way}, fcn_INTERNAL_differenceText(horse, gluedPaths{ith_way}));
end
stepLines = {};
end % Ends fcn_INTERNAL_drawGlueHorse

%% fcn_INTERNAL_plotTimes
function fcn_INTERNAL_plotTimes(tileAxes, timing, fontSize)
% Both ways' times against the size of the map, on logarithmic scales
colors = fcn_INTERNAL_colors();
set(tileAxes, 'XScale', 'log', 'YScale', 'log');
plot(tileAxes, timing.Ncorners, 1000*timing.SecondsWhole, '.-', 'Color', colors.Outline, 'LineWidth', 2.5, 'MarkerSize', 20);
plot(tileAxes, timing.Ncorners, 1000*timing.SecondsPieces, '.-', 'Color', colors.Skeleton, 'LineWidth', 2.5, 'MarkerSize', 20);
text(tileAxes, timing.Ncorners(end-1), 1000*timing.SecondsWhole(end-1), 'all at once  ', 'Color', colors.Outline, 'FontWeight', 'bold', 'FontSize', fontSize, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
text(tileAxes, timing.Ncorners(end), 1000*timing.SecondsPieces(end-1)/1.15, 'piece by piece', 'Color', colors.Skeleton, 'FontWeight', 'bold', 'FontSize', fontSize, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
allTimes = 1000*[timing.SecondsWhole timing.SecondsPieces];
set(tileAxes, 'XLim', [0.8*timing.Ncorners(1) 1.25*timing.Ncorners(end)], 'YLim', [0.5*min(allTimes) 2*max(allTimes)], 'XTick', timing.Ncorners, 'YTickMode', 'auto', 'FontSize', fontSize, 'Box', 'off', 'YGrid', 'on', 'YMinorGrid', 'off');
xlabel(tileAxes, 'corners of the map');
ylabel(tileAxes, 'time (ms)');
end % Ends fcn_INTERNAL_plotTimes

%% fcn_INTERNAL_drawTimes
function stepLines = fcn_INTERNAL_drawTimes(demoAxes, timing)
% The times, and beside them why
colors = fcn_INTERNAL_colors();
[demoFigure, ~, areaBox] = fcn_INTERNAL_slots(demoAxes, 0);
halfWidth = areaBox(3)/2;
tileAxes = fcn_INTERNAL_tileAxes(demoFigure, [areaBox(1)+65 areaBox(2)+50 halfWidth-85 areaBox(4)-110]);
fcn_INTERNAL_plotTimes(tileAxes, timing, 10);
if max(timing.Difference) < 1E-6
	evidence = 'cutting included; both gave the same skeleton';
else
	evidence = sprintf('the two differ by up to %.1g m', max(timing.Difference));
end
fcn_INTERNAL_tileTitle(tileAxes, 'Time, on this computer', evidence);
tileAxes = fcn_INTERNAL_tileAxes(demoFigure, [areaBox(1)+halfWidth+65 areaBox(2)+50 halfWidth-85 areaBox(4)-110]);
bar(tileAxes, 1:numel(timing.Ncorners), timing.WallsPerPiece, 0.6, 'FaceColor', colors.Skeleton, 'FaceAlpha', 0.7, 'EdgeColor', 'none');
text(tileAxes, 1:numel(timing.Ncorners), timing.WallsPerPiece, compose('%.0f', timing.WallsPerPiece), 'FontSize', 11, 'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
set(tileAxes, 'XLim', [0.4 numel(timing.Ncorners)+0.6], 'YLim', [0 1.3*max(timing.WallsPerPiece)], 'XTick', 1:numel(timing.Ncorners), 'XTickLabel', string(timing.Ncorners), 'YTickMode', 'auto', 'FontSize', 10, 'Box', 'off', 'YGrid', 'on');
xlabel(tileAxes, 'corners of the map');
ylabel(tileAxes, 'walls to count for one piece');
fcn_INTERNAL_tileTitle(tileAxes, 'Why: each piece is a small problem', 'the average number of walls that can reach into a piece');
stepLines = {};
end % Ends fcn_INTERNAL_drawTimes

%% fcn_INTERNAL_drawSummary
function stepLines = fcn_INTERNAL_drawSummary(demoAxes, ell, bay, horse, timing)
% Four claims, each with its picture and a number that shows it
[demoFigure, slotOf] = fcn_INTERNAL_slots(demoAxes, 40);
tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(1));
fcn_INTERNAL_plotPieces(tileAxes, ell, 'paths', 2.25);
fcn_INTERNAL_plotFirstMoves(tileAxes, ell, 1.2, [3 22]);
fcn_INTERNAL_tileView(tileAxes, fcn_INTERNAL_viewOf(ell));
fcn_INTERNAL_tileTitle(tileAxes, 'Inward corners say where to cut', 'only the skeleton''s first step is needed (panels 1 to 3)');

tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(2));
fcn_INTERNAL_plotOwn(tileAxes, bay, 'walls', [1.25 6 2]);
fcn_INTERNAL_tileView(tileAxes, fcn_INTERNAL_viewOf(bay));
allShares = 100*[bay.Own.paths.SameShare bay.Own.bisectors.SameShare bay.Own.walls.SameShare bay.Own.pairs.SameShare];
fcn_INTERNAL_tileTitle(tileAxes, 'Each piece holds part of the original skeleton', sprintf('%.0f%% to %.0f%% here (blue), depending on the cuts (panel 4)', min(allShares), max(allShares)));

tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(3));
fcn_INTERNAL_plotGlued(tileAxes, horse, horse.PathsAllWalls, [4 1.25]);
fcn_INTERNAL_tileTitle(tileAxes, 'The pieces give the whole skeleton', 'if each counts the walls that can reach in (panels 7 to 9)');

tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(4) + [55 40 -60 -40]);
fcn_INTERNAL_plotTimes(tileAxes, timing, 9);
fcn_INTERNAL_tileTitle(tileAxes, 'Long shapes save time', sprintf('%.0f times faster at %d corners (panel 10)', timing.SecondsWhole(end)/timing.SecondsPieces(end), timing.Ncorners(end)));
stepLines = {};
end % Ends fcn_INTERNAL_drawSummary

%% fcn_INTERNAL_slots
function [demoFigure, slotOf, areaBox] = fcn_INTERNAL_slots(demoAxes, titleRoom)
% Hides the main axes and gives the places of four tiles, two by two, in
% pixels: from under the narration down to the buttons, with titleRoom above
% each for its title. areaBox is the whole area.
set(demoAxes, 'Visible', 'off');
demoAxes.Toolbar.Visible = 'off'; % its button would sit on a tile's title
demoFigure = ancestor(demoAxes, 'figure');
figureBox = getpixelposition(demoFigure);
plotBox = getpixelposition(demoAxes);
areaTop = plotBox(2) + plotBox(4) + 30;
areaBottom = plotBox(2);
buttonStrip = findobj(demoFigure, 'Tag', 'demoPanels_strip');
if ~isempty(buttonStrip)
	stripBox = getpixelposition(buttonStrip(1));
	areaBottom = stripBox(2) + stripBox(4) + 12;
end
sideMargin = 16;
columnGap = 22;
slotWidth = (figureBox(3) - 2*sideMargin - columnGap)/2;
slotHeight = (areaTop - areaBottom)/2 - titleRoom;
slotLeft = sideMargin + [0 1 0 1]*(slotWidth + columnGap);
slotBottom = areaBottom + [1 1 0 0]*(slotHeight + titleRoom);
slotOf = @(k) [slotLeft(k) slotBottom(k) slotWidth slotHeight];
areaBox = [sideMargin areaBottom figureBox(3)-2*sideMargin areaTop-areaBottom];
end % Ends fcn_INTERNAL_slots

%% fcn_INTERNAL_tileAxes
function tileAxes = fcn_INTERNAL_tileAxes(demoFigure, pixelPosition)
% One tile: an axes at pixelPosition (then normalized, so it follows the
% figure), with the Tag the navigator deletes it by
tileAxes = axes(demoFigure, 'Units', 'pixels', 'InnerPosition', pixelPosition, 'Tag', 'demoPanels_tile');
set(tileAxes, 'Units', 'normalized');
tileAxes.Toolbar.Visible = 'off';
hold(tileAxes, 'on');
set(tileAxes, 'XTick', [], 'YTick', [], 'Box', 'on');
end % Ends fcn_INTERNAL_tileAxes

%% fcn_INTERNAL_tileView
function fcn_INTERNAL_tileView(tileAxes, viewLimits)
% Shows viewLimits [xmin xmax ymin ymax] with equal axes, filling the tile:
% the direction with room to spare shows more
tileBox = getpixelposition(tileAxes);
viewWidth = viewLimits(2) - viewLimits(1);
viewHeight = viewLimits(4) - viewLimits(3);
extraWidth = max(0, viewHeight*tileBox(3)/tileBox(4) - viewWidth);
extraHeight = max(0, viewWidth*tileBox(4)/tileBox(3) - viewHeight);
axis(tileAxes, viewLimits + [-extraWidth extraWidth -extraHeight extraHeight]/2);
daspect(tileAxes, [1 1 1]);
set(tileAxes, 'XTick', [], 'YTick', []);
end % Ends fcn_INTERNAL_tileView

%% fcn_INTERNAL_tileTitle
function fcn_INTERNAL_tileTitle(tileAxes, claimText, evidenceText)
% A tile's title lines: the claim (bold), and the number that shows it
[titleHandle, subtitleHandle] = title(tileAxes, claimText, evidenceText, 'Interpreter', 'none');
set(titleHandle, 'FontWeight', 'bold', 'FontSize', 10, 'Visible', 'on');
set(subtitleHandle, 'FontSize', 8, 'Color', [0.2 0.2 0.2], 'Visible', 'on');
end % Ends fcn_INTERNAL_tileTitle

%% fcn_INTERNAL_printCalls
function fcn_INTERNAL_printCalls()
% Prints, after the demo, where its commands are and the calls behind it,
% ready to copy
callLines = {
	'The commands of this demo are in the script:';
	['     ' which('script_demo_VSkel_convexPieces')];
	'To open it, type:  edit script_demo_VSkel_convexPieces';
	'';
	'The inward corners and their first moves (panel 1):';
	'     loops = fcn_VSkel_loadTestShape(''drawn horse'');';
	'     firstStep = fcn_VSkel_findFirstStep(loops, FigNum=1);';
	'';
	'The shape as convex pieces; CutStyle is ''paths'', ''bisectors'', ''walls'' or ''pairs'' (panels 3 to 6):';
	'     decomposition = fcn_VSkel_decomposeToConvex(loops, CutStyle=''pairs'', FigNum=2);';
	'     firstPiece = decomposition.Pieces(1).Vertices;';
	'';
	'The skeleton each piece has by itself (panels 2 to 5):';
	'     ownPaths = fcn_VSkel_skeletonOfPieces(decomposition, GlueStyle=''separate'', FigNum=3);';
	'Its paths between two real walls, those to keep; use CutStyle=''paths'' for this (panel 7):';
	'     isKept = all(ownPaths.Walls>0, 2);';
	'';
	'The skeleton of the whole shape, from the pieces (panel 9):';
	'     skeletonPaths = fcn_VSkel_skeletonOfPieces(decomposition, FigNum=4);';
	'';
	'The study behind it: Documents/Documentation_VertexSkeleton_research_convexPieces.md, sections 6 to 8'};
fprintf(1, '\n');
fprintf(1, '%s\n', callLines{:});
fprintf(1, '\n');
end % Ends fcn_INTERNAL_printCalls
