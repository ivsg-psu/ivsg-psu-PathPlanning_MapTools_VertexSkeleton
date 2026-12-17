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
% until the figure is closed. Colours: each shape's original outline gray,
% the shapes at the present value pale blue with dark blue edges, seeds
% (what is left at a shape's last event) red dots.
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
growOutlines = fcn_VSkel_animateField(field, growthValues, Alignment='expansion', FigNum=-1);
mergeOutlines = fcn_VSkel_animateField(field, growthValues, Alignment='expansion', Contact='merge', FigNum=-1);
[stopOutlines, ~, stopExpansions] = fcn_VSkel_animateField(field, growthValues, Alignment='expansion', Contact='stop', FigNum=-1);
warning(warningState);

% The tree grown back to full size from its skeleton pruned by 0 to 3 depths
treeMember = field(strcmp({field.Name}, 'tree'));
treeOutlines = cell(4,1);
warningState = warning('off','VSkel:shapeAtExpansion:pastFirstOutwardEvent');
for pruneLevels = 0:3
	treeOutlines{pruneLevels+1} = fcn_VSkel_shapeAtExpansion(treeMember.Stored, treeMember.FinalCut, PruneLevels=pruneLevels, FigNum=-1);
end
warning(warningState);

% One view for every field panel: everything drawn in any of them
allDrawn = vertcat(cutOutlines{:}, growOutlines{:}, mergeOutlines{:});
allDrawn = allDrawn(~isnan(allDrawn(:,1)),:);
margin = 0.4;
fieldLimits = [min(allDrawn(:,1))-margin max(allDrawn(:,1))+margin min(allDrawn(:,2))-margin max(allDrawn(:,2))+margin];

%% The panels
panels = struct('Lines', {}, 'Nsteps', {}, 'Seconds', {}, 'DrawFcn', {});
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 1: a field of six separate shapes, each with its own vertex skeleton (fcn_VSkel_fieldBuild finds them once)';
	'Red: each shape''s seed, what is left at its last event, the point (or points) it shrinks to'}, ...
	1, secondsPerPanel+1, @(demoAxes, stepIndex) fcn_INTERNAL_drawField(demoAxes, field, repmat({zeros(0,2)}, 1, numel(field)), fieldLimits, true, {}));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 2: one cut for all (Alignment=''cut''): every shape''s walls move in by the same c';
	'Thin shapes vanish first. The number on each shape is its expansion e: how far it still is from its own seed'}, ...
	numel(cutValues), secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawField(demoAxes, field, cutOutlines(stepIndex,:), fieldLimits, false, ...
	compose('e = %.2f', cutExpansions(stepIndex,:)), sprintf('c = %.2f m for every shape', cutValues(stepIndex))));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 3: one expansion for all (Alignment=''expansion''): every shape grows from its own seed by the same e';
	'Thick shapes reach their original size later. Shapes that meet overlap (Contact=''overlap''); a shape stops where its own outline would cross'}, ...
	numel(growthValues), secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawField(demoAxes, field, growOutlines(stepIndex,:), fieldLimits, true, {}, ...
	sprintf('e = %.2f m for every shape', growthValues(stepIndex))));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 4: the same growth with Contact=''merge'': shapes that touch are drawn as one shape, the union of their outlines';
	'Contact=''mergeSkeleton'' (not shown) instead gives the joined shape a skeleton of its own from the moment it forms'}, ...
	numel(growthValues), secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawField(demoAxes, field, mergeOutlines(stepIndex,:), fieldLimits, true, {}, ...
	sprintf('e = %.2f m for every shape', growthValues(stepIndex))));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 5: Contact=''stop'': the whole field stops growing at the first touch anywhere';
	'Each later step shows the field as it was when the first two shapes met'}, ...
	numel(growthValues), secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawField(demoAxes, field, stopOutlines(stepIndex,:), fieldLimits, true, {}, ...
	sprintf('asked for e = %.2f m; drawn at e = %.2f m', growthValues(stepIndex), stopExpansions(stepIndex,1))));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 6: one shape grown back to full size from its skeleton pruned by N depths (fcn_VSkel_shapeAtExpansion, PruneLevels=N)';
	'Each depth pruned removes the paths of one stretch of cut; the shape keeps sharp corners, and a pruned tip grows into a spike'}, ...
	4, secondsPerPanel-1, @(demoAxes, stepIndex) fcn_INTERNAL_drawPruned(demoAxes, treeMember, treeOutlines{stepIndex}, stepIndex-1));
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
function stepLines = fcn_INTERNAL_drawField(demoAxes, field, outlines, fieldLimits, flagShowSeeds, memberLabels, stepText)
% One step of a field panel: each shape's original outline gray, its
% outline at this value pale blue with dark blue edges (a merged group's
% one outline drawn once), seeds red when asked, and a label at each
% shape's middle when given
if nargin < 7
	stepText = '';
end
for ith_member = 1:numel(field)
	startPoints = field(ith_member).Stored.Base{1};
	plot(demoAxes, startPoints(:,1), startPoints(:,2), '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 1, 'HandleVisibility', 'off');
end
warningState = warning('off','MATLAB:polyshape:repairedBySimplify');
for ith_member = 1:numel(field)
	thisOutline = outlines{ith_member};
	if isempty(thisOutline) || any(cellfun(@(otherOutline) isequaln(otherOutline, thisOutline), outlines(1:ith_member-1)))
		continue
	end
	thisShape = fcn_INTERNAL_outlineShape(thisOutline);
	if thisShape.NumRegions > 0
		plot(demoAxes, thisShape, 'FaceColor', [0.88 0.93 0.99], 'FaceAlpha', 0.8, ...
			'EdgeColor', [0.03 0.19 0.42], 'LineWidth', 1.5, 'HandleVisibility', 'off');
	else
		plot(demoAxes, thisOutline(:,1), thisOutline(:,2), '.-', 'Color', [0.8 0.1 0.1], 'MarkerSize', 14, 'HandleVisibility', 'off');
	end
end
warning(warningState);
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
function stepLines = fcn_INTERNAL_drawPruned(demoAxes, treeMember, prunedOutline, pruneLevels)
% The tree's original outline black, its skeleton pruned by pruneLevels
% depths and grown back to full size pale blue (pieces may overlap: drawn
% as their union)
originalPoints = treeMember.Stored.Base{1};
warningState = warning('off','MATLAB:polyshape:repairedBySimplify');
if ~isempty(prunedOutline)
	plot(demoAxes, fcn_INTERNAL_outlineShape(prunedOutline), 'FaceColor', [0.88 0.93 0.99], 'FaceAlpha', 0.9, ...
		'EdgeColor', [0.03 0.19 0.42], 'LineWidth', 1.5, 'HandleVisibility', 'off');
end
warning(warningState);
plot(demoAxes, originalPoints(:,1), originalPoints(:,2), '-', 'Color', [0 0 0], 'LineWidth', 1, 'HandleVisibility', 'off');
allPoints = [originalPoints; prunedOutline];
allPoints = allPoints(~isnan(allPoints(:,1)),:);
axis(demoAxes, 'equal');
axis(demoAxes, [min(allPoints(:,1))-0.3 max(allPoints(:,1))+0.3 min(allPoints(:,2))-0.3 max(allPoints(:,2))+0.3]);
grid(demoAxes, 'on');
ylabel(demoAxes, 'y (m)');
xlabel(demoAxes, 'x (m)');
Ncorners = sum(~isnan(prunedOutline(:,1))) - sum(isnan(prunedOutline(:,1)));
stepLines = {sprintf('Pruned by N = %d depths: %d corners (the original has %d)', pruneLevels, Ncorners, ...
	sum(~isnan(originalPoints(:,1))) - sum(isnan(originalPoints(:,1))))};
end % Ends fcn_INTERNAL_drawPruned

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
