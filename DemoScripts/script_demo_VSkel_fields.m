% script_demo_VSkel_fields.m
% Demo: a field of shapes. Several separate shapes, each with its own
% vertex skeleton; how a shape grows, as the open space around it shrinks;
% every shape cut by the same amount (thin shapes vanish first), or grown
% from its own seed by the same amount; what happens where shapes meet
% (overlap, merge, or the whole field stops); and one shape rebuilt from a
% skeleton whose outer branches are pruned.
%
% How to run: first run script_demo_VSkel from the repo root (it puts
% this repo's folders on the path), then either choose this demo from its
% menu, or type:
%       script_demo_VSkel_fields
% To open it at a given panel (the explanation file names panels), set
% demoStartPanel first, for example:
%       demoStartPanel = 4; script_demo_VSkel_fields
%
% It shows its work in one figure of panels, with buttons along the bottom
% to go back and forward, and to play slower or faster
% (fcn_VSkel_demoPanels). Before the figure opens it prints one line while
% it prepares the panels (a few seconds). It plays by itself, then waits
% until the figure is closed. Colours: each shape's original outline dark
% gray, its vertex skeleton very light gray; the shapes at the present value
% pale blue with dark blue edges; seeds (what is left at a shape's last
% event) red dots; open space pale yellow; pruned branches red.
% Explanation: Documents/Documentation_VSkel_DemoExplanation_fields.md
%
% This script was written on 2026_12_17 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v1.0 (2026-12-06)

% REVISION HISTORY:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write: menu demo 10, fields of shapes (VertexSkeleton card #1, Q171 A, D069)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - after Sean's reviews (T014, T014b): every panel shows the vertex
%   % skeletons, very light gray, and darker outlines; shapes grow through the
%   % open space around them and no longer stop (Q189 A), shown first on the
%   % horse in a box (new panel 2); the pruning panel prunes whole branches,
%   % from a corner to the first junction, and the shape is rebuilt with flat
%   % ends (Q190 A)

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerPanel = 3;          % how long a still panel shows while playing
secondsPerStep = 0.5;         % how long each step of a moving panel shows
shapeSize = 3;                % each shape is scaled so its larger side is this long, m
shapeGap = 0.8;               % the space between neighbouring shapes, m
boxMargin = 3;                % the box around the horse is this far from it (panel 2), m
largestGrowth = 0.9;          % how far the horse grows in its box (panel 2), m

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
goalText = sprintf('%s: a field of shapes that shrink, grow and meet', demoLabel);

%% The field: six shapes in two rows, each scaled to the same size
fprintf(1,'Preparing the fields demo: six skeletons and every panel''s outlines (a few seconds)...\n');
rowShapes = {{'square','L, unequal widths','drawn tree'}, {'drawn horse','drawn dog','single bush'}};
loopsList = {};
shapeNames = {};
for ith_row = 1:numel(rowShapes)
	xStart = 0;
	yStart = -(ith_row-1)*(shapeSize + shapeGap);
	for ith_shape = 1:numel(rowShapes{ith_row})
		theseLoops = fcn_VSkel_loadTestShape(rowShapes{ith_row}{ith_shape});
		allPoints = vertcat(theseLoops{:});
		lowCorner = min(allPoints,[],1);
		scale = shapeSize/max(max(allPoints,[],1) - lowCorner);
		loopsList{end+1} = cellfun(@(oneLoop) (oneLoop - lowCorner)*scale + [xStart yStart], theseLoops, 'UniformOutput', false); %#ok<SAGROW>
		shapeNames{end+1} = strrep(rowShapes{ith_row}{ith_shape}, 'drawn ', ''); %#ok<SAGROW>
		xStart = xStart + (max(allPoints(:,1)) - lowCorner(1))*scale + shapeGap;
	end
end
field = fcn_VSkel_fieldBuild(loopsList, Names=shapeNames, FigNum=-1);
largestFinalCut = max([field.FinalCut]);
for ith_member = 1:numel(field)
	field(ith_member).SkeletonLines = fcn_INTERNAL_pathLines(field(ith_member).Stored, field(ith_member).FinalCut);
end

%% The horse in a box: the skeleton of the open space between them
% The library puts its box far away (fcn_VSkel_openSpaceSkeleton). Here the
% box is close, so that both can be seen moving. The box is an outer loop,
% counter-clockwise; the horse is a hole in it, clockwise.
horseLoop = field(strcmp({field.Name}, 'horse')).Loops{1};
boxLow = min(horseLoop) - boxMargin;
boxHigh = max(horseLoop) + boxMargin;
boxLoop = [boxLow; boxHigh(1) boxLow(2); boxHigh; boxLow(1) boxHigh(2); boxLow];
[openCuts, openSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton({boxLoop, flipud(horseLoop)}, FigNum=-1);
horseInBox.Stored = fcn_VSkel_storeSkeleton(openCuts, openSkeleton, FigNum=-1);
horseInBox.Outward = field(strcmp({field.Name}, 'horse')).Outward;
horseInBox.HorseLoop = horseLoop;
horseInBox.BoxLoop = boxLoop;
boxGrowths = linspace(0, largestGrowth, 16);

%% Every panel's outlines, found once (fcn_VSkel_animateField with no figure)
cutValues = linspace(0, largestFinalCut, 14);
[cutOutlines, ~, cutExpansions] = fcn_VSkel_animateField(field, cutValues, FigNum=-1);
growthValues = linspace(0, 1.3*largestFinalCut, 16);
growOutlines = fcn_VSkel_animateField(field, growthValues, Alignment='expansion', FigNum=-1);
mergeOutlines = fcn_VSkel_animateField(field, growthValues, Alignment='expansion', Contact='merge', FigNum=-1);
[stopOutlines, ~, stopExpansions] = fcn_VSkel_animateField(field, growthValues, Alignment='expansion', Contact='stop', FigNum=-1);

% The tree rebuilt from its skeleton pruned by 0, 1 and 2 levels of branches
treeMember = field(strcmp({field.Name}, 'tree'));
prunedTrees = struct('Loops',{},'Nodes',{},'Edges',{},'Kept',{});
for pruneLevels = 0:2
	[prunedLoops, nodes, edges, keptEdges] = fcn_VSkel_shapeFromPrunedSkeleton(treeMember.Cuts, treeMember.Skeleton, Levels=pruneLevels, FigNum=-1);
	prunedTrees(end+1) = struct('Loops',{prunedLoops}, 'Nodes',nodes, 'Edges',edges, 'Kept',keptEdges); %#ok<SAGROW>
end

% One view for the field panels: the originals, with room for growth. The
% sharpest tips grow out of it
allDrawn = vertcat(growOutlines{1,:}, cutOutlines{1,:});
allDrawn = allDrawn(~isnan(allDrawn(:,1)),:);
originalLimits = [min(allDrawn(:,1)) max(allDrawn(:,1)) min(allDrawn(:,2)) max(allDrawn(:,2))];
stillLimits = originalLimits + 0.5*[-1 1 -1 1];
growLimits = originalLimits + 2*[-1 1 -1 1];

%% The panels
panels = struct('Lines', {}, 'Nsteps', {}, 'Seconds', {}, 'DrawFcn', {});
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 1: a field of six separate shapes, each with its own vertex skeleton (light gray)';
	'Red: each shape''s seed, the point (or points) it shrinks to'}, ...
	1, secondsPerPanel+1, @(demoAxes, stepIndex) fcn_INTERNAL_drawField(demoAxes, field, repmat({zeros(0,2)}, 1, numel(field)), stillLimits, true, {}, ''));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 2: a shape grows exactly as the open space around it shrinks. Here a horse stands in a box';
	'Light gray: the skeleton of the open space (yellow), the paths the horse''s corners follow as it grows'}, ...
	numel(boxGrowths), secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawOpenSpace(demoAxes, horseInBox, boxGrowths(stepIndex)));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 3: one cut for all (Alignment=''cut''): every shape''s walls move in by the same c';
	'Thin shapes vanish first. Under each shape, its expansion e: how far it still is from its own seed'}, ...
	numel(cutValues), secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawField(demoAxes, field, cutOutlines(stepIndex,:), stillLimits, false, ...
	compose('e = %.2f', cutExpansions(stepIndex,:)), sprintf('c = %.2f m for every shape', cutValues(stepIndex))));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 4: one expansion for all (Alignment=''expansion''): every shape grows from its own seed by the same e';
	'Past its original outline, each grows through the open space, as in panel 2. Shapes that meet overlap'}, ...
	numel(growthValues), secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawField(demoAxes, field, growOutlines(stepIndex,:), growLimits, true, {}, ...
	sprintf('e = %.2f m for every shape', growthValues(stepIndex))));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 5: the same growth with Contact=''merge'': shapes that touch are drawn as one shape';
	'Contact=''mergeSkeleton'' (not shown) also gives the joined shape a skeleton of its own'}, ...
	numel(growthValues), secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawField(demoAxes, field, mergeOutlines(stepIndex,:), growLimits, true, {}, ...
	sprintf('e = %.2f m for every shape', growthValues(stepIndex))));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 6: Contact=''stop'': the whole field stops growing when any two shapes first touch';
	'Each later step shows the field as it was then'}, ...
	numel(growthValues), secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawField(demoAxes, field, stopOutlines(stepIndex,:), growLimits, true, {}, ...
	sprintf('asked for e = %.2f m; drawn at e = %.2f m', growthValues(stepIndex), stopExpansions(stepIndex,1))));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 7: pruning. Left: N levels of branches (red) are cut from the skeleton. Right: the shape rebuilt from the rest';
	'One level is every branch from a corner to the first junction. A pruned end is closed by a flat wall'}, ...
	numel(prunedTrees), secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawPruned(demoAxes, treeMember, prunedTrees, stepIndex));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Summary: the calls that make each panel, for copying'}, ...
	1, secondsPerPanel+3, @(demoAxes, stepIndex) fcn_INTERNAL_drawSummary(demoAxes));

%% Show the panels
fcn_VSkel_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VSkel_fields', StartPanel=startPanel);


%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|  |_|\__,_|_|_| |_|\___|\__|_|\___/|_| |_|___/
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
colors.Outline   = [0.35 0.35 0.35];  % the original outlines
colors.Skeleton  = [0.78 0.78 0.78];  % skeletons
colors.ShapeFace = [0.88 0.93 0.99];  % the shapes now
colors.ShapeEdge = [0.03 0.19 0.42];
colors.Red       = [0.80 0.10 0.10];  % seeds, lines, pruned branches
colors.OpenSpace = [1.00 0.97 0.86];  % open space
end % Ends fcn_INTERNAL_colors

%% fcn_INTERNAL_drawField
function stepLines = fcn_INTERNAL_drawField(demoAxes, field, outlines, fieldLimits, flagShowSeeds, memberLabels, stepText)
% One step of a field panel: each shape's outline at this value pale blue
% with dark blue edges (a merged group's one outline drawn once), then its
% skeleton very light gray and its original outline dark gray, seeds red
% when asked, a label under each shape when given, and its name above it
colors = fcn_INTERNAL_colors();
linesLeft = nan(1,2);   % shapes with no area left (lines, points): drawn red, over the skeletons
warningState = warning('off','MATLAB:polyshape:repairedBySimplify');
for ith_member = 1:numel(field)
	thisOutline = outlines{ith_member};
	if isempty(thisOutline) || any(cellfun(@(otherOutline) isequaln(otherOutline, thisOutline), outlines(1:ith_member-1)))
		continue
	end
	thisShape = fcn_INTERNAL_outlineShape(thisOutline);
	if thisShape.NumRegions > 0
		plot(demoAxes, thisShape, 'FaceColor', colors.ShapeFace, 'FaceAlpha', 0.7, ...
			'EdgeColor', colors.ShapeEdge, 'LineWidth', 1.5, 'HandleVisibility', 'off');
	else
		linesLeft = [linesLeft; thisOutline; nan nan]; %#ok<AGROW>
	end
end
warning(warningState);
for ith_member = 1:numel(field)
	skeletonLines = field(ith_member).SkeletonLines;
	plot(demoAxes, skeletonLines(:,1), skeletonLines(:,2), '-', 'Color', colors.Skeleton, 'LineWidth', 0.75, 'HandleVisibility', 'off');
	startPoints = field(ith_member).Stored.Base{1};
	plot(demoAxes, startPoints(:,1), startPoints(:,2), '-', 'Color', colors.Outline, 'LineWidth', 1.25, 'HandleVisibility', 'off');
end
plot(demoAxes, linesLeft(:,1), linesLeft(:,2), '.-', 'Color', colors.Red, 'LineWidth', 1.5, 'MarkerSize', 14, 'HandleVisibility', 'off');
if flagShowSeeds
	for ith_member = 1:numel(field)
		seedPoints = field(ith_member).Seed;
		plot(demoAxes, seedPoints(:,1), seedPoints(:,2), '.', 'Color', colors.Red, 'MarkerSize', 14, 'HandleVisibility', 'off');
	end
end
for ith_member = 1:numel(field)
	startPoints = field(ith_member).Stored.Base{1};
	startPoints = startPoints(~isnan(startPoints(:,1)),:);
	text(demoAxes, mean(startPoints(:,1)), max(startPoints(:,2)) + 0.25, field(ith_member).Name, ...
		'HorizontalAlignment','center', 'FontSize', 8, 'Color', [0.4 0.4 0.4], 'Interpreter', 'none');
	if ~isempty(memberLabels)
		text(demoAxes, mean(startPoints(:,1)), min(startPoints(:,2)) - 0.25, memberLabels{ith_member}, ...
			'HorizontalAlignment','center', 'FontSize', 8);
	end
end
axis(demoAxes, 'equal');
axis(demoAxes, fieldLimits);
grid(demoAxes, 'on');
ylabel(demoAxes, 'y (m)');
xlabel(demoAxes, 'x (m)');
if isempty(stepText)
	stepLines = {};
else
	stepLines = {stepText};
end
end % Ends fcn_INTERNAL_drawField

%% fcn_INTERNAL_drawOpenSpace
function stepLines = fcn_INTERNAL_drawOpenSpace(demoAxes, horseInBox, growth)
% The horse in its box, both moved by the growth: the open space between
% them yellow, the grown horse pale blue, the paths followed so far light
% gray, the box and the horse as they were dark gray
colors = fcn_INTERNAL_colors();
warningState = warning('off','MATLAB:polyshape:repairedBySimplify');
openSpace = fcn_INTERNAL_outlineShape(fcn_VSkel_shapeAtCut(horseInBox.Stored, growth, FigNum=-1));
grownPoints = fcn_VSkel_shapeAtCut(horseInBox.Outward, growth, FigNum=-1);
grownHorse = fcn_INTERNAL_outlineShape(grownPoints);
plot(demoAxes, openSpace, 'FaceColor', colors.OpenSpace, 'FaceAlpha', 1, 'EdgeColor', 'none', 'HandleVisibility', 'off');
plot(demoAxes, grownHorse, 'FaceColor', colors.ShapeFace, 'FaceAlpha', 1, 'EdgeColor', colors.ShapeEdge, 'LineWidth', 1.5, 'HandleVisibility', 'off');
warning(warningState);
pathLines = fcn_INTERNAL_pathLines(horseInBox.Stored, growth);
plot(demoAxes, pathLines(:,1), pathLines(:,2), '-', 'Color', colors.Skeleton, 'LineWidth', 0.75, 'HandleVisibility', 'off');
plot(demoAxes, horseInBox.HorseLoop(:,1), horseInBox.HorseLoop(:,2), '-', 'Color', colors.Outline, 'LineWidth', 1.25, 'HandleVisibility', 'off');
plot(demoAxes, horseInBox.BoxLoop(:,1), horseInBox.BoxLoop(:,2), '-', 'Color', colors.Outline, 'LineWidth', 1.25, 'HandleVisibility', 'off');
axis(demoAxes, 'equal');
axis(demoAxes, [min(horseInBox.BoxLoop(:,1))-0.3 max(horseInBox.BoxLoop(:,1))+0.3 min(horseInBox.BoxLoop(:,2))-0.3 max(horseInBox.BoxLoop(:,2))+0.3]);
grid(demoAxes, 'on');
ylabel(demoAxes, 'y (m)');
xlabel(demoAxes, 'x (m)');
countCorners = @(outlinePoints) sum(~isnan(outlinePoints(:,1))) - sum(isnan(outlinePoints(:,1)));
stepLines = {sprintf('grown by %.2f m: %d corners (the horse has %d); gaps fill, and corners merge', ...
	growth, countCorners(grownPoints), countCorners(horseInBox.Outward.Base{1}))};
end % Ends fcn_INTERNAL_drawOpenSpace

%% fcn_INTERNAL_drawPruned
function stepLines = fcn_INTERNAL_drawPruned(demoAxes, treeMember, prunedTrees, stepIndex)
% Two pictures side by side. Left: the tree and its skeleton, light gray,
% with the branches the pruning removes in red. Right: the skeleton that is
% left, and the shape rebuilt from it, over the original outline.
colors = fcn_INTERNAL_colors();
thisTree = prunedTrees(stepIndex);
originalPoints = treeMember.Stored.Base{1};
rightShift = [max(originalPoints(:,1)) - min(originalPoints(:,1)) + 0.8, 0];
keptLines = fcn_INTERNAL_edgeLines(thisTree.Nodes, thisTree.Edges(thisTree.Kept,1:2));
prunedLines = fcn_INTERNAL_edgeLines(thisTree.Nodes, thisTree.Edges(~thisTree.Kept,1:2));

% Left: before
plot(demoAxes, originalPoints(:,1), originalPoints(:,2), '-', 'Color', colors.Outline, 'LineWidth', 1.25, 'HandleVisibility', 'off');
plot(demoAxes, keptLines(:,1), keptLines(:,2), '-', 'Color', colors.Skeleton, 'LineWidth', 1.5, 'DisplayName', 'Skeleton kept');
plot(demoAxes, prunedLines(:,1), prunedLines(:,2), '-', 'Color', colors.Red, 'LineWidth', 1.5, 'DisplayName', 'Pruned branches');

% Right: after
for ith_loop = 1:numel(thisTree.Loops)
	thisLoop = thisTree.Loops{ith_loop} + rightShift;
	newShape = plot(demoAxes, polyshape(thisLoop(1:end-1,:)), 'FaceColor', colors.ShapeFace, 'FaceAlpha', 1, ...
		'EdgeColor', colors.ShapeEdge, 'LineWidth', 2, 'DisplayName', 'Rebuilt shape');
	if ith_loop > 1
		newShape.HandleVisibility = 'off';
	end
end
plot(demoAxes, originalPoints(:,1)+rightShift(1), originalPoints(:,2), '-', 'Color', colors.Outline, 'LineWidth', 0.75, 'DisplayName', 'Original outline');
plot(demoAxes, keptLines(:,1)+rightShift(1), keptLines(:,2), '-', 'Color', colors.Skeleton, 'LineWidth', 1.5, 'HandleVisibility', 'off');

axis(demoAxes, 'equal');
axis(demoAxes, [min(originalPoints(:,1))-0.3 max(originalPoints(:,1))+rightShift(1)+0.3 min(originalPoints(:,2))-0.3 max(originalPoints(:,2))+0.3]);
grid(demoAxes, 'on');
ylabel(demoAxes, 'y (m)');
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal', 'FontSize', 8);
originalArea = area(fcn_INTERNAL_outlineShape(originalPoints));
newArea = sum(cellfun(@(thisLoop) area(polyshape(thisLoop(1:end-1,:))), thisTree.Loops));
stepLines = {sprintf('N = %d: the rebuilt shape has %.1f%% of the original''s area', stepIndex-1, 100*newArea/originalArea)};
end % Ends fcn_INTERNAL_drawPruned

%% fcn_INTERNAL_drawSummary
function stepLines = fcn_INTERNAL_drawSummary(demoAxes)
% The calls, as text (lines kept to about 68 characters, so they fit)
summaryText = {
	'\bfBuild the field once\rm';
	'1  field = fcn\_VSkel\_fieldBuild(loopsList, Names=names);';
	'';
	'\bfOne shape, grown through the open space\rm';
	'2  grown = fcn\_VSkel\_openSpaceSkeleton(loops);';
	'   outline = fcn\_VSkel\_shapeAtCut(grown, growth);';
	'';
	'\bfThe field at one value\rm';
	'3  fcn\_VSkel\_fieldAtValue(field, c)';
	'4  fcn\_VSkel\_fieldAtValue(field, e, Alignment=''expansion'')';
	'5  ... Alignment=''expansion'', Contact=''merge''';
	'6  ... Alignment=''expansion'', Contact=''stop''';
	'';
	'\bfMany values, a GIF\rm';
	'fcn\_VSkel\_animateField(field, values, GifFile=''f.gif'')';
	'';
	'\bfOne shape, its skeleton pruned by N levels of branches\rm';
	'7  fcn\_VSkel\_shapeFromPrunedSkeleton(cuts, skeleton, Levels=N)'};
text(demoAxes, 0, 0.5, summaryText, 'Units', 'normalized', 'FontName', 'FixedWidth', 'FontSize', 8, ...
	'VerticalAlignment', 'middle', 'Interpreter', 'tex');
axis(demoAxes, 'off');
stepLines = {};
end % Ends fcn_INTERNAL_drawSummary

%% fcn_INTERNAL_pathLines
function linePoints = fcn_INTERNAL_pathLines(storedSkeleton, lastCut)
% The paths the corners of a stored skeleton follow, from a cut of 0 to
% lastCut, as points with a NaN row after each path, ready to plot
linePoints = nan(1,2);
for ith_stretch = find(storedSkeleton.Cuts(:)' < lastCut)
	if ith_stretch < numel(storedSkeleton.Cuts)
		stepLength = min(lastCut, storedSkeleton.Cuts(ith_stretch+1)) - storedSkeleton.Cuts(ith_stretch);
	else
		stepLength = lastCut - storedSkeleton.Cuts(ith_stretch);
	end
	pathStarts = storedSkeleton.Base{ith_stretch};
	pathPoints = nan(3*size(pathStarts,1), 2);
	pathPoints(1:3:end,:) = pathStarts;
	pathPoints(2:3:end,:) = pathStarts + storedSkeleton.Direction{ith_stretch}*stepLength;
	linePoints = [linePoints; pathPoints]; %#ok<AGROW>
end
end % Ends fcn_INTERNAL_pathLines

%% fcn_INTERNAL_edgeLines
function linePoints = fcn_INTERNAL_edgeLines(nodes, edgeNodes)
% Lines between pairs of nodes, with a NaN row after each; one NaN row when
% there are none
linePoints = nan(max(1,3*size(edgeNodes,1)), 2);
if ~isempty(edgeNodes)
	linePoints(1:3:end,:) = nodes(edgeNodes(:,1),:);
	linePoints(2:3:end,:) = nodes(edgeNodes(:,2),:);
end
end % Ends fcn_INTERNAL_edgeLines

%% fcn_INTERNAL_outlineShape
function shape = fcn_INTERNAL_outlineShape(outlinePoints)
% The area an outline encloses, as a polyshape: its loops with area only
% (loops of a line segment or a point are left out), counter-clockwise
% loops joined, clockwise loops (holes) taken away
shape = polyshape();
holes = polyshape();
loopBreaks = [0; find(isnan(outlinePoints(:,1))); size(outlinePoints,1)+1];
for ith_loop = 1:numel(loopBreaks)-1
	thisLoop = outlinePoints(loopBreaks(ith_loop)+1:loopBreaks(ith_loop+1)-1, :);
	if size(thisLoop,1) < 4
		continue
	end
	loopArea = 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
	if loopArea > 0
		shape = union(shape, polyshape(thisLoop(1:end-1,:)));
	elseif loopArea < 0
		holes = union(holes, polyshape(flipud(thisLoop(1:end-1,:))));
	end
end
if holes.NumRegions > 0
	shape = subtract(shape, holes);
end
end % Ends fcn_INTERNAL_outlineShape
