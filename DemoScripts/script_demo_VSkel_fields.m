% script_demo_VSkel_fields.m
% Demo: a field of shapes. Several separate shapes, each with its own
% vertex skeleton, drawn together: every shape cut by the same amount (thin
% shapes vanish first), or every shape grown from its own seed by the same
% amount; what happens where shapes meet (overlap, merge, or the whole
% field stops); and one shape grown back from a skeleton pruned by depth.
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
% pale blue with dark blue edges, or tan once a shape has stopped growing
% because its own outline met itself (a ring shows where); seeds (what is
% left at a shape's last event) red dots.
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
% - after Sean's review (T014): every panel shows the vertex skeletons, very
%   % light gray, and darker outlines; a shape that stops growing turns tan,
%   % with a ring where its own outline met itself and the e it stopped at
%   % (panels 3 to 5); panel 6 shows the tree's skeleton before and after the
%   % pruning, side by side, up to 12 depths

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerPanel = 3;          % how long a still panel shows while playing
secondsPerStep = 0.5;         % how long each step of a moving panel shows
shapeSize = 3;                % each shape is scaled so its larger side is this long, m
shapeGap = 0.8;               % the space between neighbouring shapes, m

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
goalText = sprintf('%s: a field of shapes: one cut for all, one expansion for all, where shapes meet', demoLabel);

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

%% Every panel's outlines, found once (fcn_VSkel_animateField with no figure)
% The warnings for shapes that stop growing at their first outward event
% are expected here: the drawn shapes have narrow gaps that close soon
warningState = warning('off','VSkel:animateField:pastFirstOutwardEvent');
cutValues = linspace(0, largestFinalCut, 14);
[cutOutlines, ~, cutExpansions] = fcn_VSkel_animateField(field, cutValues, FigNum=-1);
growthValues = linspace(0, 1.3*largestFinalCut, 16);
[growOutlines, growCuts] = fcn_VSkel_animateField(field, growthValues, Alignment='expansion', FigNum=-1);
[mergeOutlines, mergeCuts] = fcn_VSkel_animateField(field, growthValues, Alignment='expansion', Contact='merge', FigNum=-1);
[stopOutlines, stopCuts, stopExpansions] = fcn_VSkel_animateField(field, growthValues, Alignment='expansion', Contact='stop', FigNum=-1);
warning(warningState);

% The tree grown back to full size from its skeleton pruned by 0 to 12 depths
treeMember = field(strcmp({field.Name}, 'tree'));
pruneLevelsShown = [0 1 2 3 6 12];
treeOutlines = cell(numel(pruneLevelsShown),1);
warningState = warning('off','VSkel:shapeAtExpansion:pastFirstOutwardEvent');
for ith_level = 1:numel(pruneLevelsShown)
	treeOutlines{ith_level} = fcn_VSkel_shapeAtExpansion(treeMember.Stored, treeMember.FinalCut, PruneLevels=pruneLevelsShown(ith_level), FigNum=-1);
end
warning(warningState);

% What every field panel draws for each shape: the lines of its skeleton, and,
% for a shape that stops growing, where its own outline meets itself
for ith_member = 1:numel(field)
	field(ith_member).SkeletonLines = fcn_INTERNAL_skeletonLines(field(ith_member), 1:numel(field(ith_member).Cuts)-1);
	field(ith_member).ClosingPoint = fcn_INTERNAL_closingPoint(field(ith_member));
end

% One view for every field panel: everything drawn in any of them
allDrawn = vertcat(cutOutlines{:}, growOutlines{:}, mergeOutlines{:});
allDrawn = allDrawn(~isnan(allDrawn(:,1)),:);
margin = 0.4;
fieldLimits = [min(allDrawn(:,1))-margin max(allDrawn(:,1))+margin min(allDrawn(:,2))-margin max(allDrawn(:,2))+margin];

%% The panels
panels = struct('Lines', {}, 'Nsteps', {}, 'Seconds', {}, 'DrawFcn', {});
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 1: a field of six separate shapes, each with its own vertex skeleton (fcn_VSkel_fieldBuild finds them once)';
	'Light gray: the skeletons, the paths the corners follow. Red: each shape''s seed, the point (or points) it shrinks to'}, ...
	1, secondsPerPanel+1, @(demoAxes, stepIndex) fcn_INTERNAL_drawField(demoAxes, field, repmat({zeros(0,2)}, 1, numel(field)), fieldLimits, true, {}, '', []));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 2: one cut for all (Alignment=''cut''): every shape''s walls move in by the same c';
	'Thin shapes vanish first. The number on each shape is its expansion e: how far it still is from its own seed'}, ...
	numel(cutValues), secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawField(demoAxes, field, cutOutlines(stepIndex,:), fieldLimits, false, ...
	compose('e = %.2f', cutExpansions(stepIndex,:)), sprintf('c = %.2f m for every shape', cutValues(stepIndex)), []));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 3: one expansion for all (Alignment=''expansion''): different shapes may overlap, but no shape may cross itself';
	'Tan: stopped, a gap of its own has closed (ring). The square and the L have no such gap, so they grow on'}, ...
	numel(growthValues), secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawField(demoAxes, field, growOutlines(stepIndex,:), fieldLimits, true, {}, ...
	sprintf('e = %.2f m asked for every shape', growthValues(stepIndex)), growCuts(stepIndex,:)));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 4: the same growth with Contact=''merge'': shapes that touch are drawn as one shape, the union of their outlines';
	'Tan shapes have stopped at their own closed gaps, as in panel 3. Contact=''mergeSkeleton'' (not shown) gives the joined shape its own skeleton'}, ...
	numel(growthValues), secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawField(demoAxes, field, mergeOutlines(stepIndex,:), fieldLimits, true, {}, ...
	sprintf('e = %.2f m asked for every shape', growthValues(stepIndex)), mergeCuts(stepIndex,:)));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 5: Contact=''stop'': the whole field stops growing when any two different shapes first touch';
	'Each later step shows the field as it was when the first two shapes met'}, ...
	numel(growthValues), secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawField(demoAxes, field, stopOutlines(stepIndex,:), fieldLimits, true, {}, ...
	sprintf('asked for e = %.2f m; drawn at e = %.2f m', growthValues(stepIndex), stopExpansions(stepIndex,1)), stopCuts(stepIndex,:)));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 6: a skeleton pruned by N depths (left: the red paths go), then grown back to full size (right; PruneLevels=N)';
	'A depth is the cut between two events. Most corners regrow in place (dotted); merged ones regrow as one, often a spike'}, ...
	numel(pruneLevelsShown), secondsPerPanel-1, @(demoAxes, stepIndex) fcn_INTERNAL_drawPruned(demoAxes, treeMember, treeOutlines, pruneLevelsShown, stepIndex));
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

%% fcn_INTERNAL_drawField
function stepLines = fcn_INTERNAL_drawField(demoAxes, field, outlines, fieldLimits, flagShowSeeds, memberLabels, stepText, drawnCuts)
% One step of a field panel: each shape's outline at this value pale blue with
% dark blue edges (a merged group's one outline drawn once), its skeleton very
% light gray and its original outline dark gray on top, seeds red when asked,
% and a label under each shape when given. drawnCuts, the cut each shape is
% drawn at ([] when no shape can stop), says which shapes have stopped growing
% at their first outward event: these are tan, with a ring where their own
% outline met itself, and the e at which they stopped.
if isempty(drawnCuts)
	flagStopped = false(1,numel(field));
else
	flagStopped = isfinite([field.FirstOutwardCut]) & abs(reshape(drawnCuts,1,[]) - [field.FirstOutwardCut]) < 1E-9;
end
linesLeft = nan(1,2);   % shapes with no area left (lines, points): drawn red, over the skeletons
warningState = warning('off','MATLAB:polyshape:repairedBySimplify');
for ith_member = 1:numel(field)
	thisOutline = outlines{ith_member};
	if isempty(thisOutline) || any(cellfun(@(otherOutline) isequaln(otherOutline, thisOutline), outlines(1:ith_member-1)))
		continue
	end
	thisShape = fcn_INTERNAL_outlineShape(thisOutline);
	if thisShape.NumRegions > 0
		faceColor = [0.88 0.93 0.99];
		edgeColor = [0.03 0.19 0.42];
		flagSharesOutline = cellfun(@(otherOutline) isequaln(otherOutline, thisOutline), outlines);
		if all(flagStopped(flagSharesOutline))
			faceColor = [0.98 0.90 0.74];   % this shape has stopped growing
			edgeColor = [0.62 0.38 0.05];
		end
		plot(demoAxes, thisShape, 'FaceColor', faceColor, 'FaceAlpha', 0.8, ...
			'EdgeColor', edgeColor, 'LineWidth', 1.5, 'HandleVisibility', 'off');
	else
		linesLeft = [linesLeft; thisOutline; nan nan]; %#ok<AGROW>
	end
end
warning(warningState);
for ith_member = 1:numel(field)
	skeletonLines = field(ith_member).SkeletonLines;
	plot(demoAxes, skeletonLines(:,1), skeletonLines(:,2), '-', 'Color', [0.78 0.78 0.78], 'LineWidth', 0.75, 'HandleVisibility', 'off');
	startPoints = field(ith_member).Stored.Base{1};
	plot(demoAxes, startPoints(:,1), startPoints(:,2), '-', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.25, 'HandleVisibility', 'off');
end
plot(demoAxes, linesLeft(:,1), linesLeft(:,2), '.-', 'Color', [0.8 0.1 0.1], 'LineWidth', 1.5, 'MarkerSize', 14, 'HandleVisibility', 'off');
for ith_member = find(flagStopped)
	closingPoint = field(ith_member).ClosingPoint;
	plot(demoAxes, closingPoint(1), closingPoint(2), 'o', 'Color', [0.85 0.1 0.1], 'MarkerSize', 11, 'LineWidth', 2, 'HandleVisibility', 'off');
	startPoints = field(ith_member).Stored.Base{1};
	startPoints = startPoints(~isnan(startPoints(:,1)),:);
	text(demoAxes, mean(startPoints(:,1)), min(startPoints(:,2)) - 0.22, sprintf('stopped at e = %.2f', field(ith_member).FinalCut - field(ith_member).FirstOutwardCut), ...
		'HorizontalAlignment','center', 'FontSize', 8, 'Color', [0.62 0.38 0.05]);
end
if flagShowSeeds
	for ith_member = 1:numel(field)
		seedPoints = field(ith_member).Seed;
		plot(demoAxes, seedPoints(:,1), seedPoints(:,2), '.', 'Color', [0.8 0.1 0.1], 'MarkerSize', 14, 'HandleVisibility', 'off');
	end
end
for ith_member = 1:numel(memberLabels)
	startPoints = field(ith_member).Stored.Base{1};
	startPoints = startPoints(~isnan(startPoints(:,1)),:);
	text(demoAxes, mean(startPoints(:,1)), min(startPoints(:,2)) - 0.25, memberLabels{ith_member}, ...
		'HorizontalAlignment','center', 'FontSize', 8);
end
for ith_member = 1:numel(field)
	startPoints = field(ith_member).Stored.Base{1};
	startPoints = startPoints(~isnan(startPoints(:,1)),:);
	text(demoAxes, mean(startPoints(:,1)), max(startPoints(:,2)) + 0.25, field(ith_member).Name, ...
		'HorizontalAlignment','center', 'FontSize', 8, 'Color', [0.4 0.4 0.4], 'Interpreter', 'none');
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

%% fcn_INTERNAL_drawPruned
function stepLines = fcn_INTERNAL_drawPruned(demoAxes, treeMember, treeOutlines, pruneLevelsShown, stepIndex)
% Two pictures side by side. Left: the tree and its full skeleton, the paths
% that the pruning removes (depths 1 to N) red. Right: the skeleton that is
% left (black), and the shape grown back from it to full size: each corner
% goes on outward in a straight line (dotted). Pieces of a pruned shape may
% overlap: drawn as their union. The view is the same at every step.
pruneLevels = pruneLevelsShown(stepIndex);
prunedOutline = treeOutlines{stepIndex};
originalPoints = treeMember.Stored.Base{1};
allPoints = vertcat(originalPoints, treeOutlines{:});
allPoints = allPoints(~isnan(allPoints(:,1)),:);
rightShift = [max(originalPoints(:,1)) - min(allPoints(:,1)) + 0.6, 0];
lastStretch = numel(treeMember.Cuts)-1;
removedLines = fcn_INTERNAL_skeletonLines(treeMember, 1:pruneLevels);
keptLines = fcn_INTERNAL_skeletonLines(treeMember, pruneLevels+1:lastStretch);
outlineColor = [0.35 0.35 0.35];

% Left: before the pruning
plot(demoAxes, originalPoints(:,1), originalPoints(:,2), '-', 'Color', outlineColor, 'LineWidth', 1.25, 'HandleVisibility', 'off');
plot(demoAxes, keptLines(:,1), keptLines(:,2), '-', 'Color', [0 0 0], 'LineWidth', 1, 'DisplayName', 'Skeleton kept');
plot(demoAxes, removedLines(:,1), removedLines(:,2), '-', 'Color', [0.85 0.1 0.1], 'LineWidth', 2.5, 'DisplayName', 'Pruned away');

% Right: after it, grown back to full size
warningState = warning('off','MATLAB:polyshape:repairedBySimplify');
plot(demoAxes, translate(fcn_INTERNAL_outlineShape(prunedOutline), rightShift), 'FaceColor', [0.88 0.93 0.99], 'FaceAlpha', 0.9, ...
	'EdgeColor', [0.03 0.19 0.42], 'LineWidth', 1.5, 'DisplayName', 'Grown back');
warning(warningState);
baseOutline = treeMember.Stored.Base{pruneLevels+1};
regrowth = nan(3*size(baseOutline,1), 2);
regrowth(1:3:end,:) = baseOutline;
regrowth(2:3:end,:) = prunedOutline;
plot(demoAxes, regrowth(:,1)+rightShift(1), regrowth(:,2), ':', 'Color', [0.9 0.45 0.05], 'LineWidth', 1.5, 'DisplayName', 'Regrown');
plot(demoAxes, keptLines(:,1)+rightShift(1), keptLines(:,2), '-', 'Color', [0 0 0], 'LineWidth', 1, 'HandleVisibility', 'off');
plot(demoAxes, originalPoints(:,1)+rightShift(1), originalPoints(:,2), '-', 'Color', outlineColor, 'LineWidth', 1.25, 'HandleVisibility', 'off');

axis(demoAxes, 'equal');
axis(demoAxes, [min(originalPoints(:,1))-0.3 max(allPoints(:,1))+rightShift(1)+0.3 min(allPoints(:,2))-0.3 max(allPoints(:,2))+0.3]);
grid(demoAxes, 'on');
ylabel(demoAxes, 'y (m)');
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal', 'FontSize', 8);
countCorners = @(outlinePoints) sum(~isnan(outlinePoints(:,1))) - sum(isnan(outlinePoints(:,1)));
stepLines = {sprintf('N = %d: the paths of the first %.3f m of cut removed (of %.3f m); %d corners grow back, of %d', pruneLevels, ...
	treeMember.Cuts(pruneLevels+1), treeMember.FinalCut, countCorners(prunedOutline), countCorners(originalPoints))};
end % Ends fcn_INTERNAL_drawPruned

%% fcn_INTERNAL_skeletonLines
function linePoints = fcn_INTERNAL_skeletonLines(member, stretches)
% The paths the corners follow over the listed stretches of cut (stretch d
% runs from event d to event d+1), as points with a NaN row after each path,
% ready to plot; one NaN row when there are none
linePoints = nan(1,2);
for ith_stretch = stretches
	stepLength = member.Cuts(ith_stretch+1) - member.Cuts(ith_stretch);
	for ith_piece = 1:numel(member.Skeleton(ith_stretch).polytope)
		thisPiece = member.Skeleton(ith_stretch).polytope(ith_piece);
		if isempty(thisPiece.Faces)
			continue   % a finished point does not move
		end
		pathPoints = nan(3*size(thisPiece.Vertices,1), 2);
		pathPoints(1:3:end,:) = thisPiece.Vertices;
		pathPoints(2:3:end,:) = thisPiece.Vertices + thisPiece.vector_direction_of_unit_cut*stepLength;
		linePoints = [linePoints; pathPoints]; %#ok<AGROW>
	end
end
end % Ends fcn_INTERNAL_skeletonLines

%% fcn_INTERNAL_closingPoint
function closingPoint = fcn_INTERNAL_closingPoint(member)
% Where a shape's own outline meets itself at its first outward event: the
% corner that is then nearest to a wall it does not belong to; NaN for a
% shape that never stops
closingPoint = nan(1,2);
if ~isfinite(member.FirstOutwardCut)
	return
end
outlineThen = member.Stored.Base{1} + member.Stored.Direction{1}*member.FirstOutwardCut;
loopBreaks = [0; find(isnan(outlineThen(:,1)))];
smallestGap = Inf;
for ith_loop = 1:numel(loopBreaks)-1
	thisLoop = outlineThen(loopBreaks(ith_loop)+1:loopBreaks(ith_loop+1)-1,:);
	corners = thisLoop(1:end-1,:);
	Nwalls = size(corners,1);
	for ith_wall = 1:Nwalls
		wallVector = thisLoop(ith_wall+1,:) - thisLoop(ith_wall,:);
		shareAlong = max(0, min(1, ((corners - thisLoop(ith_wall,:))*wallVector')/max(wallVector*wallVector', eps)));
		gaps = vecnorm(corners - (thisLoop(ith_wall,:) + shareAlong*wallVector), 2, 2);
		gaps([ith_wall mod(ith_wall,Nwalls)+1]) = Inf;   % the wall's own corners
		[thisGap, nearestCorner] = min(gaps);
		if thisGap < smallestGap
			smallestGap = thisGap;
			closingPoint = corners(nearestCorner,:);
		end
	end
end
end % Ends fcn_INTERNAL_closingPoint

%% fcn_INTERNAL_drawSummary
function stepLines = fcn_INTERNAL_drawSummary(demoAxes)
% The calls, as text (lines kept to about 68 characters, so they fit)
summaryText = {
	'\bfBuild the field once\rm';
	'field = fcn\_VSkel\_fieldBuild(loopsList, Names=names);';
	'';
	'\bfThe field at one value\rm';
	'2  fcn\_VSkel\_fieldAtValue(field, c)';
	'3  fcn\_VSkel\_fieldAtValue(field, e, Alignment=''expansion'')';
	'4  ... Alignment=''expansion'', Contact=''merge''';
	'5  ... Alignment=''expansion'', Contact=''stop''';
	'   [outlines, cuts, expansions, touching, groups] = ...';
	'';
	'\bfMany values, a GIF\rm';
	'fcn\_VSkel\_animateField(field, values, GifFile=''f.gif'')';
	'';
	'\bfOne shape, pruned by depth\rm';
	'6  fcn\_VSkel\_shapeAtExpansion(stored, e, PruneLevels=N)'};
text(demoAxes, 0, 0.5, summaryText, 'Units', 'normalized', 'FontName', 'FixedWidth', 'FontSize', 8, ...
	'VerticalAlignment', 'middle', 'Interpreter', 'tex');
axis(demoAxes, 'off');
stepLines = {};
end % Ends fcn_INTERNAL_drawSummary

%% fcn_INTERNAL_outlineShape
function shape = fcn_INTERNAL_outlineShape(outlinePoints)
% The area an outline encloses, as a polyshape: its loops with area only
% (loops of a line segment or a point are left out), counter-clockwise
% loops joined (pieces of a pruned shape may overlap: their union),
% clockwise loops (holes) taken away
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
