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
% until the figure is closed; then it prints the calls behind each panel, to
% copy, in the Command Window. Colours: each shape's original outline dark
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
% - the last panel is a visual summary, four claims each with its picture and
%   % a number that shows it; the list of calls is printed in the Command
%   % Window after the demo
% - the pruning panel names its x axis itself; before, the name was left
%   % over from the panel before it (VertexSkeleton W069)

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

% The evidence for the summary: at one cut, which shapes are gone; the grown
% horse's area against MATLAB's own polybuffer (sharp corners, in 100 small
% steps); and how many corner branches one level of pruning removes
summary.CutStep = 7;
summary.GrowStep = 9;
summary.BoxGrowth = boxGrowths(8);
summary.GoneNames = strjoin({field(cutExpansions(summary.CutStep,:) <= 0).Name}, ', ');
warningState = warning('off','MATLAB:polyshape:repairedBySimplify'); % polyshape tidies a corner on a straight wall
grownHorse = fcn_INTERNAL_outlineShape(fcn_VSkel_shapeAtCut(horseInBox.Outward, summary.BoxGrowth, FigNum=-1));
bufferedHorse = polyshape(horseLoop(1:end-1,:)*1000); % polybuffer rounds least at a large size
for ith_step = 1:100
	bufferedHorse = polybuffer(bufferedHorse, summary.BoxGrowth*1000/100, 'JointType', 'miter', 'MiterLimit', 1000);
end
warning(warningState);
summary.AreaDifference = abs(area(grownHorse) - area(bufferedHorse)/1000^2)/area(grownHorse);
summary.Nbranches = sum(prunedTrees(2).Edges(~prunedTrees(2).Kept,3) == 0);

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
summaryLines = {'Summary: a shape shrinks along its own skeleton, and grows along the skeleton of the space around it';
	'Each picture shows one point of the demo, with a number that proves it'};
panels(end+1) = fcn_INTERNAL_panel(summaryLines, ...
	1, secondsPerPanel+5, @(demoAxes, stepIndex) fcn_INTERNAL_drawSummary(demoAxes, field, horseInBox, prunedTrees, summary, ...
	{cutOutlines, growOutlines, mergeOutlines, stopOutlines}, {cutValues, growthValues, stopExpansions}, stillLimits));

%% Show the panels
fcn_VSkel_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VSkel_fields', StartPanel=startPanel);

%% After the demo: the calls behind each panel, to copy
fcn_INTERNAL_printCalls();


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
demoAxes.Toolbar.Visible = 'on'; % the summary's tiles turn it off
fcn_INTERNAL_drawFieldLayers(demoAxes, field, outlines);
colors = fcn_INTERNAL_colors();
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

%% fcn_INTERNAL_drawFieldLayers
function fcn_INTERNAL_drawFieldLayers(demoAxes, field, outlines)
% The field at one value, without names or labels: each shape's outline now,
% its skeleton, and its original outline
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
end % Ends fcn_INTERNAL_drawFieldLayers

%% fcn_INTERNAL_drawOpenSpace
function stepLines = fcn_INTERNAL_drawOpenSpace(demoAxes, horseInBox, growth)
% The horse in its box, both moved by the growth: the open space between
% them yellow, the grown horse pale blue, the paths followed so far light
% gray, the box and the horse as they were dark gray
demoAxes.Toolbar.Visible = 'on'; % the summary's tiles turn it off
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
demoAxes.Toolbar.Visible = 'on'; % the summary's tiles turn it off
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
xlabel(demoAxes, 'x (m)');
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal', 'FontSize', 8);
originalArea = area(fcn_INTERNAL_outlineShape(originalPoints));
newArea = sum(cellfun(@(thisLoop) area(polyshape(thisLoop(1:end-1,:))), thisTree.Loops));
stepLines = {sprintf('N = %d: the rebuilt shape has %.1f%% of the original''s area', stepIndex-1, 100*newArea/originalArea)};
end % Ends fcn_INTERNAL_drawPruned

%% fcn_INTERNAL_drawSummary
function stepLines = fcn_INTERNAL_drawSummary(demoAxes, field, horseInBox, prunedTrees, summary, outlineSets, valueSets, stillLimits)
% Four claims, each with its picture and a number that shows it, two by two
% under the narration. The tiles are axes with the Tag 'demoPanels_tile'; the
% navigator deletes them before the next step.
[cutOutlines, growOutlines, mergeOutlines, stopOutlines] = outlineSets{:};
[cutValues, growthValues, stopExpansions] = valueSets{:};
colors = fcn_INTERNAL_colors();
set(demoAxes, 'Visible', 'off');
demoAxes.Toolbar.Visible = 'off'; % its button would sit on a tile's title

% The four slots, in pixels: from under the narration down to the buttons,
% with room above each for its title and its number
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
titleRoom = 40;
sideMargin = 16;
columnGap = 22;
slotWidth = (figureBox(3) - 2*sideMargin - columnGap)/2;
slotHeight = (areaTop - areaBottom)/2 - titleRoom;
slotLeft = sideMargin + [0 1 0 1]*(slotWidth + columnGap);
slotBottom = areaBottom + [1 1 0 0]*(slotHeight + titleRoom);
slotOf = @(k) [slotLeft(k) slotBottom(k) slotWidth slotHeight];

% 1. One cut for all: thin shapes vanish first
tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(1));
fcn_INTERNAL_drawFieldLayers(tileAxes, field, cutOutlines(summary.CutStep,:));
fcn_INTERNAL_tileView(tileAxes, stillLimits);
fcn_INTERNAL_tileTitle(tileAxes, 'One cut for all: thin shapes vanish first', ...
	sprintf('cut by %.2f m: %s are gone (panel 3)', cutValues(summary.CutStep), summary.GoneNames));

% 2. Growing: the open space around the shape shrinks
tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(2));
fcn_INTERNAL_drawOpenSpace(tileAxes, horseInBox, summary.BoxGrowth);
grid(tileAxes, 'off');
xlabel(tileAxes, '');
ylabel(tileAxes, '');
tileAxes.Toolbar.Visible = 'off';
horseMargin = 1.6;
fcn_INTERNAL_tileView(tileAxes, [min(horseInBox.HorseLoop(:,1))-horseMargin max(horseInBox.HorseLoop(:,1))+horseMargin ...
	min(horseInBox.HorseLoop(:,2))-horseMargin max(horseInBox.HorseLoop(:,2))+horseMargin]);
if summary.AreaDifference < 1E-5
	evidenceText = sprintf('grown by %.2f m: same area as MATLAB''s polybuffer, to 0.001%% (panel 2)', summary.BoxGrowth);
else
	evidenceText = sprintf('grown by %.2f m: area %.2g%% off MATLAB''s polybuffer (panel 2)', summary.BoxGrowth, 100*summary.AreaDifference);
end
fcn_INTERNAL_tileTitle(tileAxes, 'A shape grows as the open space around it shrinks', evidenceText);

% 3. Where grown shapes meet: three choices, side by side in one slot
titleAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(3));
set(titleAxes, 'Visible', 'off');
fcn_INTERNAL_tileTitle(titleAxes, 'Where grown shapes meet, you choose', ...
	sprintf('horse and dog at e = %.2f m; ''stop'' holds at the first touch, %.2f m (panels 4-6)', growthValues(summary.GrowStep), stopExpansions(summary.GrowStep,1)));
% The view: where the horse (left) and the dog (right) grow into each other
horsePoints = field(strcmp({field.Name}, 'horse')).Stored.Base{1};
dogPoints = field(strcmp({field.Name}, 'dog')).Stored.Base{1};
meetingPlace = [(max(horsePoints(:,1)) + min(dogPoints(:,1)))/2, (min(dogPoints(:,2)) + max(dogPoints(:,2)))/2];
meetingView = [meetingPlace(1)-1.5 meetingPlace(1)+1.5 meetingPlace(2)-1.9 meetingPlace(2)+1.9];
choiceNames = {'overlap', 'merge', 'stop'};
choiceOutlines = {growOutlines, mergeOutlines, stopOutlines};
choiceGap = 6;
choiceWidth = (slotWidth - 2*choiceGap)/3;
for ith_choice = 1:3
	tileAxes = fcn_INTERNAL_tileAxes(demoFigure, [slotLeft(3) + (ith_choice-1)*(choiceWidth + choiceGap), slotBottom(3) + 18, choiceWidth, slotHeight - 18]);
	fcn_INTERNAL_drawFieldLayers(tileAxes, field, choiceOutlines{ith_choice}(summary.GrowStep,:));
	fcn_INTERNAL_tileView(tileAxes, meetingView);
	xlabel(tileAxes, choiceNames{ith_choice}, 'FontSize', 9, 'Color', [0 0 0]);
end

% 4. Pruning: the outer branches carry little of the shape
thisTree = prunedTrees(2);
originalPoints = field(strcmp({field.Name}, 'tree')).Stored.Base{1};
tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(4));
treeShift = [max(originalPoints(:,1)) - min(originalPoints(:,1)) + 0.5, 0];
keptLines = fcn_INTERNAL_edgeLines(thisTree.Nodes, thisTree.Edges(thisTree.Kept,1:2));
prunedLines = fcn_INTERNAL_edgeLines(thisTree.Nodes, thisTree.Edges(~thisTree.Kept,1:2));
rebuiltLoop = thisTree.Loops{1};
plot(tileAxes, polyshape(rebuiltLoop(1:end-1,:) + treeShift), 'FaceColor', colors.ShapeFace, 'FaceAlpha', 1, 'EdgeColor', colors.ShapeEdge, 'LineWidth', 1.5);
plot(tileAxes, originalPoints(:,1), originalPoints(:,2), '-', 'Color', colors.Outline, 'LineWidth', 1.25);
plot(tileAxes, [keptLines(:,1); keptLines(:,1)+treeShift(1)], [keptLines(:,2); keptLines(:,2)], '-', 'Color', colors.Skeleton, 'LineWidth', 1.25);
plot(tileAxes, prunedLines(:,1), prunedLines(:,2), '-', 'Color', colors.Red, 'LineWidth', 1.5);
fcn_INTERNAL_tileView(tileAxes, [min(originalPoints(:,1))-0.2 max(originalPoints(:,1))+treeShift(1)+0.2 min(originalPoints(:,2))-0.15 max(originalPoints(:,2))+0.15]);
keptShare = area(polyshape(rebuiltLoop(1:end-1,:)))/area(fcn_INTERNAL_outlineShape(originalPoints));
fcn_INTERNAL_tileTitle(tileAxes, 'The outer branches carry little of the shape', ...
	sprintf('all %d corner branches (red) pruned: %.1f%% of the area comes back (panel 7)', summary.Nbranches, 100*keptShare));
stepLines = {};
end % Ends fcn_INTERNAL_drawSummary

%% fcn_INTERNAL_tileAxes
function tileAxes = fcn_INTERNAL_tileAxes(demoFigure, pixelPosition)
% One tile of the summary: an axes at pixelPosition (then normalized, so it
% follows the figure), with the Tag the navigator deletes it by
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
axis(tileAxes, 'normal');
axis(tileAxes, viewLimits + [-extraWidth extraWidth -extraHeight extraHeight]/2);
daspect(tileAxes, [1 1 1]);
set(tileAxes, 'XTick', [], 'YTick', []);
end % Ends fcn_INTERNAL_tileView

%% fcn_INTERNAL_tileTitle
function fcn_INTERNAL_tileTitle(tileAxes, claimText, evidenceText)
% A tile's two title lines: the claim (bold), and the number that shows it
[titleHandle, subtitleHandle] = title(tileAxes, claimText, evidenceText, 'Interpreter', 'none');
set(titleHandle, 'FontWeight', 'bold', 'FontSize', 10, 'Visible', 'on');
set(subtitleHandle, 'FontSize', 8, 'Color', [0.2 0.2 0.2], 'Visible', 'on');
end % Ends fcn_INTERNAL_tileTitle

%% fcn_INTERNAL_printCalls
function fcn_INTERNAL_printCalls()
% Prints, after the demo, where its commands are and the call behind each
% panel, ready to copy
callLines = {
	'The commands of this demo are in the script:';
	['     ' which('script_demo_VSkel_fields')];
	'To open it, type:  edit script_demo_VSkel_fields';
	'';
	'The calls behind each panel:';
	'  Panel 1, build the field once';
	'     field = fcn_VSkel_fieldBuild(loopsList, Names=names);';
	'  Panel 2, one shape grown through the open space around it';
	'     grown = fcn_VSkel_openSpaceSkeleton(loops);';
	'     outline = fcn_VSkel_shapeAtCut(grown, growth);';
	'  Panel 3, one cut for all';
	'     outlines = fcn_VSkel_fieldAtValue(field, c);';
	'  Panel 4, one expansion for all';
	'     outlines = fcn_VSkel_fieldAtValue(field, e, Alignment=''expansion'');';
	'  Panel 5, shapes that touch become one';
	'     outlines = fcn_VSkel_fieldAtValue(field, e, Alignment=''expansion'', Contact=''merge'');';
	'  Panel 6, the field stops at the first touch';
	'     outlines = fcn_VSkel_fieldAtValue(field, e, Alignment=''expansion'', Contact=''stop'');';
	'  Panel 7, a shape rebuilt from its skeleton pruned by N levels of branches';
	'     loops = fcn_VSkel_shapeFromPrunedSkeleton(cut_distance, vertexSkeleton, Levels=N);';
	'  Many values at once, saved as a GIF';
	'     fcn_VSkel_animateField(field, values, GifFile=''field.gif'');';
	'Each function''s help explains its inputs, for example:  help fcn_VSkel_fieldAtValue'};
fprintf(1, '\n');
fprintf(1, '%s\n', callLines{:});
fprintf(1, '\n');
end % Ends fcn_INTERNAL_printCalls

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
