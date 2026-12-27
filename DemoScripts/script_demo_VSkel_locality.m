% script_demo_VSkel_locality.m
% Demo: a change in one part of a shape changes the vertex skeleton only
% nearby, and where it can change is known beforehand
% (fcn_VSkel_predictChange), without finding either skeleton. Shown on a long
% map of rooms and hallways, like that of a Dungeons and Dragons game.
%
% How to run: first run script_demo_VSkel from the repo root (it puts
% this repo's folders on the path), then either choose this demo from its
% menu, or type:
%       script_demo_VSkel_locality
% To open it at a given panel (the explanation file names panels), set
% demoStartPanel first, for example:
%       demoStartPanel = 3; script_demo_VSkel_locality
%
% It shows its work in one figure of panels, with buttons along the bottom
% to go back and forward, and to play slower or faster
% (fcn_VSkel_demoPanels). It plays by itself, then waits until the figure is
% closed; then it prints the calls behind it, to copy, in the Command
% Window. Every skeleton and prediction is worked out as the demo starts;
% only panel 6 shows stored numbers, those of the local-update study
% (Data/demoData_VSkel_localUpdate.mat, written by
% Studies/fcn_VSkel_studyLocalUpdateDemoData.m).
% Colours: the outline dark, and gray where it was before; the walls that were edited red; the skeleton
% before the edit light gray, all of it; the parts that are new after the
% edit blue; where a change was predicted to be possible, pale red.
% Explanation: Documents/Documentation_VSkel_DemoExplanation_locality.md
%
% This script was written on 2026_12_26 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v1.0 (2026-12-06)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write, as script_demo_VSkel_localUpdate: the main results of the
%   % local-update study (VertexSkeleton W061, from the study W056)
% - now about locality, on a long map, with the change predicted beforehand;
%   % the edit red, the changed branches blue, the whole old skeleton light
%   % gray, and no dotted lines (Sean, D085)

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerPanel = 6;          % how long a still panel shows while playing
secondsPerStep = 0.35;        % how long each step of the moving panel shows
Nsteps = 12;                  % steps of the moving panel
Nedits = 40;                  % random edits for panel 5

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
goalText = sprintf('%s: a local change to a shape changes its skeleton only nearby', demoLabel);

%% The map, the edits, and what each one changes
fprintf(1, 'Locality demo: finding the skeletons of about %d edited shapes (about 10 s)...\n', Nsteps + Nedits + 4);
map = fcn_VSkel_loadTestShape('rooms and hallways', Seed=1, NumRooms=9);
mapPaths = fcn_INTERNAL_findPaths(map);

% One corner of a room near the middle, pulled out step by step
pulledCorner = [80.5 4.2];
for ith_step = Nsteps:-1:1
	drag(ith_step) = fcn_INTERNAL_change('a corner moved', map, fcn_INTERNAL_moveCorners(map, pulledCorner, ith_step/Nsteps*[-2.5 2.5]), mapPaths);
end

% Four kinds of edit in four places
warehouse = fcn_VSkel_loadTestShape('warehouse with perimeter pillars');
movedPillar = warehouse;
movedPillar{3} = movedPillar{3} + [2 1.5];
kinds(4) = fcn_INTERNAL_change('A pillar moved', warehouse, movedPillar, fcn_INTERNAL_findPaths(warehouse));
plainMap = fcn_INTERNAL_dropCorners(map, [46.5 56.5 2.4 12]);
kinds(3) = fcn_INTERNAL_change('A side room added', plainMap, map, fcn_INTERNAL_findPaths(plainMap));
kinds(2) = fcn_INTERNAL_change('A hallway made wider', map, fcn_INTERNAL_moveCorners(map, [38.8 0.75; 45.7 0.75], [0 0.8]), mapPaths);
kinds(1) = drag(end);
kinds(1).Name = 'A corner moved';

% Many random edits of the map, for the shares changed and predicted
edits = fcn_INTERNAL_randomEdits(map, mapPaths, Nedits);

% The local-update study's numbers
loadedData = load('demoData_VSkel_localUpdate.mat', 'demoData');
study = loadedData.demoData;

%% The panels
panels = struct('Lines', {}, 'Nsteps', {}, 'Seconds', {}, 'DrawFcn', {});
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Panel 1: a map of rooms and hallways, %d corners, with its vertex skeleton (blue)', size(map{1},1)-1);
	'If one corner in the middle moves (red dot), how much of the skeleton must be found again?'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawMap(demoAxes, map, mapPaths, drag(end)));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 2: the corner is pulled out (red walls). Only the blue branches are new; light gray is the old skeleton';
	'The rest of the map, above, keeps its skeleton exactly'}, ...
	Nsteps, secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawChange(demoAxes, map, drag(stepIndex), 'actual'));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 3: can the extent be predicted? Yes: a point can change only if an edited wall could sweep it first';
	'That is known from the walls alone (pale red), before any skeleton is found. Step 2 adds what did change'}, ...
	2, secondsPerPanel/2, @(demoAxes, stepIndex) fcn_INTERNAL_drawChange(demoAxes, map, drag(end), fcn_INTERNAL_pick(stepIndex,{'predicted','both'})));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 4: the extent depends on the kind of edit and its place: along the edited walls, for all their length,';
	'and away from them only as far as the space is wide. Pale red: predicted. Blue: what did change'}, ...
	1, secondsPerPanel+3, @(demoAxes, stepIndex) fcn_INTERNAL_drawKinds(demoAxes, kinds));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Panel 5: %d random edits of the map, one dot each. Every change lies inside its prediction', Nedits);
	sprintf('In the middle case %.0f%% of the skeleton changed, and %.0f%% was predicted as possible', median([edits.Changed]), median([edits.Predicted]))}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawEdits(demoAxes, edits));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Panel 6: so an update can skip the rest. A study tried it on %d edits, and every result was exact', study.Nedits);
	'It pays on large outlines: small ones are found again as fast or faster. (The update is not yet a library function)'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawStudy(demoAxes, study));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Summary: a local change stays local, and where it can reach is known beforehand';
	'So a long map can be worked on piece by piece, which is what the next demo does'}, ...
	1, secondsPerPanel+4, @(demoAxes, stepIndex) fcn_INTERNAL_drawSummary(demoAxes, map, drag(end), kinds, edits, study));

%% Show the panels
fcn_VSkel_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VSkel_locality', StartPanel=startPanel);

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
colors.Floor     = [1 1 1];
colors.Outline   = 0.25*[1 1 1];
colors.OldOutline = 0.6*[1 1 1];
colors.Edited    = [0.88 0.08 0.12];
colors.Old       = 0.74*[1 1 1];
colors.Changed   = [0.05 0.35 0.90];
colors.Predicted = [1.00 0.84 0.80];
end % Ends fcn_INTERNAL_colors

%% fcn_INTERNAL_pick
function item = fcn_INTERNAL_pick(index, list)
% One item of a list (an anonymous function cannot index a list it makes)
item = list{index};
end % Ends fcn_INTERNAL_pick

%% fcn_INTERNAL_moveCorners
function loops = fcn_INTERNAL_moveCorners(loops, places, move)
% Moves the corners of the first loop nearest to these places
corners = loops{1}(1:end-1,:);
for ith_place = 1:size(places,1)
	[~, nearest] = min(vecnorm(corners - places(ith_place,:),2,2));
	corners(nearest,:) = corners(nearest,:) + move;
end
loops{1} = corners([1:end 1],:);
end % Ends fcn_INTERNAL_moveCorners

%% fcn_INTERNAL_dropCorners
function loops = fcn_INTERNAL_dropCorners(loops, box)
% Takes away the corners of the first loop in a box [xmin xmax ymin ymax]
corners = loops{1}(1:end-1,:);
isInBox = corners(:,1)>box(1) & corners(:,1)<box(2) & corners(:,2)>box(3) & corners(:,2)<box(4);
corners = corners(~isInBox,:);
loops{1} = corners([1:end 1],:);
end % Ends fcn_INTERNAL_dropCorners

%% fcn_INTERNAL_findPaths
function paths = fcn_INTERNAL_findPaths(loops)
% The skeleton's paths, [x1 y1 x2 y2] per row
skeletonPaths = fcn_VSkel_skeletonOfPieces(fcn_VSkel_decomposeToConvex(loops, FigNum=-1), FigNum=-1);
paths = [skeletonPaths.Start skeletonPaths.End];
end % Ends fcn_INTERNAL_findPaths

%% fcn_INTERNAL_cutUp
function parts = fcn_INTERNAL_cutUp(paths, longest)
% The same paths cut into parts no longer than this
lengths = vecnorm(paths(:,3:4) - paths(:,1:2),2,2);
Nparts = max(1, ceil(lengths/longest));
rows = repelem((1:size(paths,1))', Nparts);
partNumber = cell2mat(arrayfun(@(n) (1:n)', Nparts, 'UniformOutput', false));
steps = (paths(rows,3:4) - paths(rows,1:2))./Nparts(rows);
starts = paths(rows,1:2) + (partNumber-1).*steps;
parts = [starts starts+steps];
end % Ends fcn_INTERNAL_cutUp

%% fcn_INTERNAL_isOnPaths
function isOn = fcn_INTERNAL_isOnPaths(points, paths, tolerance)
% Which points lie on one of these paths?
distance = inf(size(points,1),1);
for ith_path = 1:size(paths,1)
	pathStep = paths(ith_path,3:4) - paths(ith_path,1:2);
	share = (points - paths(ith_path,1:2))*pathStep'/max(pathStep*pathStep', realmin);
	share = max(0, min(1, share));
	distance = min(distance, vecnorm(points - paths(ith_path,1:2) - share.*pathStep,2,2));
end
isOn = distance < tolerance;
end % Ends fcn_INTERNAL_isOnPaths

%% fcn_INTERNAL_compare
function [newParts, changedPercent, predictedPercent, Nmissed] = fcn_INTERNAL_compare(before, after, oldPaths, newPaths)
% The parts of the new skeleton that are not on the old one; how much of the
% skeleton that is; how much was predicted as possible; and how many changed
% parts lie outside the prediction (none, if the prediction is right)
sizeHere = max(max(before{1}) - min(before{1}));
parts = fcn_INTERNAL_cutUp(newPaths, sizeHere/400);
middles = 0.5*(parts(:,1:2) + parts(:,3:4));
isNew = ~fcn_INTERNAL_isOnPaths(middles, oldPaths, 1E-7*sizeHere);
canChange = fcn_VSkel_predictChange(before, after, middles, FigNum=-1);
lengths = vecnorm(parts(:,3:4) - parts(:,1:2),2,2);
newParts = parts(isNew,:);
changedPercent = 100*sum(lengths(isNew))/sum(lengths);
predictedPercent = 100*sum(lengths(canChange))/sum(lengths);
Nmissed = nnz(isNew & ~canChange);
end % Ends fcn_INTERNAL_compare

%% fcn_INTERNAL_change
function change = fcn_INTERNAL_change(name, before, after, oldPaths)
% Everything the panels show about one edit
change.Name = name;
change.Before = before;
change.After = after;
change.OldPaths = oldPaths;
[change.NewParts, change.ChangedPercent, change.PredictedPercent] = fcn_INTERNAL_compare(before, after, oldPaths, fcn_INTERNAL_findPaths(after));

% The edited walls: those of the new outline that the old one does not have
wallsBefore = fcn_INTERNAL_wallsOf(before);
wallsAfter  = fcn_INTERNAL_wallsOf(after);
change.EditedWalls = wallsAfter(~ismember(wallsAfter, wallsBefore, 'rows'),:);

% The view: round the edited walls and what changed. The predicted region:
% every place of a fine grid over the view
shown = [change.EditedWalls; change.NewParts];
xRange = [min(shown(:,[1 3]),[],'all') max(shown(:,[1 3]),[],'all')];
yRange = [min(shown(:,[2 4]),[],'all') max(shown(:,[2 4]),[],'all')];
halfSide = 0.62*max(diff(xRange), diff(yRange)) + 1.5;
change.View = [mean(xRange)+[-1 1]*1.3*halfSide, mean(yRange)+[-1 1]*halfSide];
change.GridX = linspace(change.View(1), change.View(2), 220);
change.GridY = linspace(change.View(3), change.View(4), 170);
[x, y] = meshgrid(change.GridX, change.GridY);
outline = fcn_INTERNAL_joined(after);
isInside = inpolygon(x, y, outline(:,1), outline(:,2));
change.CanChange = false(size(x));
change.CanChange(isInside) = fcn_VSkel_predictChange(before, after, [x(isInside) y(isInside)], FigNum=-1);
end % Ends fcn_INTERNAL_change

%% fcn_INTERNAL_wallsOf
function walls = fcn_INTERNAL_wallsOf(loops)
% Every wall as [x1 y1 x2 y2]
walls = zeros(0,4);
for ith_loop = 1:numel(loops)
	walls = [walls; loops{ith_loop}(1:end-1,:) loops{ith_loop}(2:end,:)]; %#ok<AGROW>
end
end % Ends fcn_INTERNAL_wallsOf

%% fcn_INTERNAL_joined
function points = fcn_INTERNAL_joined(loops)
% The loops one after another with a NaN row between them
points = zeros(0,2);
for ith_loop = 1:numel(loops)
	points = [points; loops{ith_loop}; nan nan]; %#ok<AGROW>
end
points = points(1:end-1,:);
end % Ends fcn_INTERNAL_joined

%% fcn_INTERNAL_randomEdits
function edits = fcn_INTERNAL_randomEdits(map, mapPaths, Nedits)
% Random corners of the map moved by up to 1.5 m, leaving out edits that make
% the outline cross itself: how much changed, and how much was predicted
randomStream = RandStream('mt19937ar', 'Seed', 3);
edits = struct('Changed', {}, 'Predicted', {}, 'Nmissed', {});
Ncorners = size(map{1},1) - 1;
warningState = warning('off', 'MATLAB:polyshape:repairedBySimplify');
while numel(edits) < Nedits
	edited = map{1}(1:end-1,:);
	ith_corner = randi(randomStream, Ncorners);
	edited(ith_corner,:) = edited(ith_corner,:) + 3*(rand(randomStream,1,2) - 0.5);
	if ~issimplified(polyshape(edited, 'Simplify', false))
		continue
	end
	after = {edited([1:end 1],:)};
	[~, changedPercent, predictedPercent, Nmissed] = fcn_INTERNAL_compare(map, after, mapPaths, fcn_INTERNAL_findPaths(after));
	edits(end+1) = struct('Changed', changedPercent, 'Predicted', predictedPercent, 'Nmissed', Nmissed); %#ok<AGROW>
end
warning(warningState);
if any([edits.Nmissed])
	warning('VSkel:changeNotPredicted', 'A change lies outside its prediction. Please report it.');
end
end % Ends fcn_INTERNAL_randomEdits

%% fcn_INTERNAL_plotPaths
function fcn_INTERNAL_plotPaths(anyAxes, paths, lineColor, lineWidth)
% Paths, [x1 y1 x2 y2] per row, as one line with gaps
gaps = nan(size(paths,1),1);
xValues = [paths(:,[1 3]) gaps]';
yValues = [paths(:,[2 4]) gaps]';
plot(anyAxes, xValues(:), yValues(:), '-', 'Color', lineColor, 'LineWidth', lineWidth);
end % Ends fcn_INTERNAL_plotPaths

%% fcn_INTERNAL_plotChange
function fcn_INTERNAL_plotChange(anyAxes, change, what, widths)
% One edit: the predicted region, the old skeleton, the new branches, the
% outline, and the edited walls on top. what: 'actual', 'predicted' or
% 'both'; widths: of the outline and of the new branches
colors = fcn_INTERNAL_colors();
if ~strcmp(what, 'actual')
	picture = repmat(reshape(colors.Predicted,1,1,3), size(change.CanChange));
	image(anyAxes, 'XData', change.GridX, 'YData', change.GridY, 'CData', picture, 'AlphaData', double(change.CanChange));
end
fcn_INTERNAL_plotPaths(anyAxes, change.OldPaths, colors.Old, 1.25);
if ~strcmp(what, 'predicted')
	fcn_INTERNAL_plotPaths(anyAxes, change.NewParts, colors.Changed, widths(2));
end
outline = fcn_INTERNAL_joined(change.Before);
plot(anyAxes, outline(:,1), outline(:,2), '-', 'Color', colors.OldOutline, 'LineWidth', widths(1));
outline = fcn_INTERNAL_joined(change.After);
plot(anyAxes, outline(:,1), outline(:,2), '-', 'Color', colors.Outline, 'LineWidth', widths(1));
fcn_INTERNAL_plotPaths(anyAxes, change.EditedWalls, colors.Edited, widths(1)+1.25);
end % Ends fcn_INTERNAL_plotChange

%% fcn_INTERNAL_wholeAndDetail
function [wholeAxes, detailAxes] = fcn_INTERNAL_wholeAndDetail(demoAxes, map)
% Two tiles: the whole map in a strip on top, and a part of it below
[demoFigure, ~, areaBox] = fcn_INTERNAL_slots(demoAxes, 0);
stripHeight = 0.24*areaBox(4);
wholeAxes = fcn_INTERNAL_tileAxes(demoFigure, [areaBox(1) areaBox(2)+areaBox(4)-stripHeight areaBox(3) stripHeight-10]);
detailAxes = fcn_INTERNAL_tileAxes(demoFigure, [areaBox(1) areaBox(2)+8 areaBox(3) areaBox(4)-stripHeight-14]);
lowest = min(map{1});
highest = max(map{1});
fcn_INTERNAL_tileView(wholeAxes, [lowest(1)-2 highest(1)+2 lowest(2)-1 highest(2)+1]);
end % Ends fcn_INTERNAL_wholeAndDetail

%% fcn_INTERNAL_drawFrame
function fcn_INTERNAL_drawFrame(wholeAxes, detailAxes)
% A box on the whole map: the part that the tile below shows
colors = fcn_INTERNAL_colors();
view = axis(detailAxes);
wholeView = axis(wholeAxes);
view(3) = max(view(3), wholeView(3)+0.3);
view(4) = min(view(4), wholeView(4)-0.3);
plot(wholeAxes, view([1 2 2 1 1]), view([3 3 4 4 3]), '-', 'Color', 0.5*[1 1 1], 'LineWidth', 1);
set([wholeAxes detailAxes], 'XColor', colors.Outline, 'YColor', colors.Outline);
end % Ends fcn_INTERNAL_drawFrame

%% fcn_INTERNAL_drawMap
function stepLines = fcn_INTERNAL_drawMap(demoAxes, map, mapPaths, change)
% The map with its skeleton, whole and in part, and the corner that will move
colors = fcn_INTERNAL_colors();
[wholeAxes, detailAxes] = fcn_INTERNAL_wholeAndDetail(demoAxes, map);
[~, moved] = max(vecnorm(change.After{1} - change.Before{1},2,2));
for anyAxes = [wholeAxes detailAxes]
	isDetail = anyAxes==detailAxes;
	fcn_INTERNAL_plotPaths(anyAxes, mapPaths, colors.Changed, 0.75+0.75*isDetail);
	plot(anyAxes, map{1}(:,1), map{1}(:,2), '-', 'Color', colors.Outline, 'LineWidth', 1.25+isDetail);
	plot(anyAxes, map{1}(moved,1), map{1}(moved,2), '.', 'Color', colors.Edited, 'MarkerSize', 20+16*isDetail);
end
fcn_INTERNAL_tileView(detailAxes, change.View);
fcn_INTERNAL_drawFrame(wholeAxes, detailAxes);
stepLines = {};
end % Ends fcn_INTERNAL_drawMap

%% fcn_INTERNAL_drawChange
function stepLines = fcn_INTERNAL_drawChange(demoAxes, map, change, what)
% One edit on the whole map and in detail
[wholeAxes, detailAxes] = fcn_INTERNAL_wholeAndDetail(demoAxes, map);
fcn_INTERNAL_plotChange(wholeAxes, change, what, [1.25 1.75]);
fcn_INTERNAL_plotChange(detailAxes, change, what, [2 3]);
fcn_INTERNAL_tileView(detailAxes, change.View);
fcn_INTERNAL_drawFrame(wholeAxes, detailAxes);
switch what
	case 'actual',    stepLines = {sprintf('%.1f%% of the skeleton is new', change.ChangedPercent)};
	case 'predicted', stepLines = {sprintf('predicted: at most %.1f%% of the skeleton can change', change.PredictedPercent)};
	otherwise,        stepLines = {sprintf('predicted: at most %.1f%%; changed: %.1f%%, all of it inside', change.PredictedPercent, change.ChangedPercent)};
end
end % Ends fcn_INTERNAL_drawChange

%% fcn_INTERNAL_drawKinds
function stepLines = fcn_INTERNAL_drawKinds(demoAxes, kinds)
% Four edits, each with its prediction and what changed
[demoFigure, slotOf] = fcn_INTERNAL_slots(demoAxes, 40);
for ith_kind = 1:4
	tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(ith_kind));
	fcn_INTERNAL_plotChange(tileAxes, kinds(ith_kind), 'both', [1.5 2.5]);
	fcn_INTERNAL_tileView(tileAxes, kinds(ith_kind).View);
	fcn_INTERNAL_tileTitle(tileAxes, kinds(ith_kind).Name, sprintf('%.0f%% of the skeleton predicted, %.0f%% changed', kinds(ith_kind).PredictedPercent, kinds(ith_kind).ChangedPercent));
end
stepLines = {};
end % Ends fcn_INTERNAL_drawKinds

%% fcn_INTERNAL_plotEdits
function fcn_INTERNAL_plotEdits(tileAxes, edits, fontSize)
% How much changed against how much was predicted; no dot can lie above the
% line where the two are equal
colors = fcn_INTERNAL_colors();
highest = 1.08*max([edits.Predicted]);
fill(tileAxes, [0 highest highest], [0 0 highest], colors.Predicted, 'EdgeColor', 'none');
plot(tileAxes, [0 highest], [0 highest], '-', 'Color', colors.Edited, 'LineWidth', 2);
scatter(tileAxes, [edits.Predicted], [edits.Changed], 4*fontSize, colors.Changed, 'filled', 'MarkerFaceAlpha', 0.7);
text(tileAxes, 0.62*highest, 0.66*highest, 'all that was predicted ', 'Color', colors.Edited, 'FontWeight', 'bold', 'FontSize', fontSize, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
set(tileAxes, 'XLim', [0 highest], 'YLim', [0 highest], 'XTickMode', 'auto', 'YTickMode', 'auto', 'FontSize', fontSize, 'Box', 'off', 'YGrid', 'on');
xlabel(tileAxes, 'predicted as possible (% of the skeleton)');
ylabel(tileAxes, 'changed (% of the skeleton)');
end % Ends fcn_INTERNAL_plotEdits

%% fcn_INTERNAL_drawEdits
function stepLines = fcn_INTERNAL_drawEdits(demoAxes, edits)
% The random edits, in axes of their own
[demoFigure, ~, areaBox] = fcn_INTERNAL_slots(demoAxes, 0);
tileAxes = fcn_INTERNAL_tileAxes(demoFigure, [areaBox(1)+75 areaBox(2)+50 areaBox(3)-115 areaBox(4)-65]);
fcn_INTERNAL_plotEdits(tileAxes, edits, 11);
stepLines = {};
end % Ends fcn_INTERNAL_drawEdits

%% fcn_INTERNAL_plotGrowth
function fcn_INTERNAL_plotGrowth(growthAxes, growth, fontSize)
% Work of a full run and of the update, both on logarithmic scales
colors = fcn_INTERNAL_colors();
set(growthAxes, 'XScale', 'log', 'YScale', 'log');
plot(growthAxes, growth.Ncorners, growth.WorkFull, '.-', 'Color', colors.Outline, 'LineWidth', 2.5, 'MarkerSize', 18);
plot(growthAxes, growth.Ncorners, growth.WorkUpdate, '.-', 'Color', colors.Changed, 'LineWidth', 2.5, 'MarkerSize', 18);
text(growthAxes, growth.Ncorners(end-1), growth.WorkFull(end-1), 'all again  ', 'Color', colors.Outline, 'FontWeight', 'bold', 'FontSize', fontSize, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
text(growthAxes, growth.Ncorners(end), growth.WorkUpdate(end)/2.2, 'the update', 'Color', colors.Changed, 'FontWeight', 'bold', 'FontSize', fontSize, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
set(growthAxes, 'XLim', [20 460], 'YLim', [30 2E5], 'XTick', growth.Ncorners, 'YTick', 10.^(2:5), 'FontSize', fontSize, 'Box', 'off', 'YGrid', 'on', 'YMinorGrid', 'off');
xlabel(growthAxes, 'corners of the outline');
ylabel(growthAxes, 'tests made');
end % Ends fcn_INTERNAL_plotGrowth

%% fcn_INTERNAL_drawStudy
function stepLines = fcn_INTERNAL_drawStudy(demoAxes, study)
% The study's work and time, side by side
colors = fcn_INTERNAL_colors();
[demoFigure, ~, areaBox] = fcn_INTERNAL_slots(demoAxes, 0);
halfWidth = areaBox(3)/2;
tileAxes = fcn_INTERNAL_tileAxes(demoFigure, [areaBox(1)+68 areaBox(2)+50 halfWidth-88 areaBox(4)-110]);
fcn_INTERNAL_plotGrowth(tileAxes, study.Growth, 10);
fcn_INTERNAL_tileTitle(tileAxes, 'Work', sprintf('at %d corners the update does %.0f%% of it', study.Growth.Ncorners(end), 100*study.Growth.WorkUpdate(end)/study.Growth.WorkFull(end)));
tileAxes = fcn_INTERNAL_tileAxes(demoFigure, [areaBox(1)+halfWidth+68 areaBox(2)+50 halfWidth-88 areaBox(4)-110]);
ratios = study.Growth.TimeRatio;
bar(tileAxes, 1:numel(ratios), ratios, 0.6, 'FaceColor', colors.Changed, 'FaceAlpha', 0.75, 'EdgeColor', 'none');
plot(tileAxes, [0.4 numel(ratios)+0.6], [1 1], '-', 'Color', colors.Outline, 'LineWidth', 2.5);
text(tileAxes, 1:numel(ratios), ratios, compose('%.1f', ratios), 'FontSize', 10, 'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
set(tileAxes, 'XLim', [0.4 numel(ratios)+0.6], 'YLim', [0 1.2*max(ratios)], 'XTick', 1:numel(ratios), 'XTickLabel', string(study.Growth.Ncorners), 'YTick', 0:3, 'FontSize', 10, 'Box', 'off');
xlabel(tileAxes, 'corners of the outline');
ylabel(tileAxes, 'time of the update');
fcn_INTERNAL_tileTitle(tileAxes, 'Time', 'dark line: finding everything again = 1');
stepLines = {};
end % Ends fcn_INTERNAL_drawStudy

%% fcn_INTERNAL_drawSummary
function stepLines = fcn_INTERNAL_drawSummary(demoAxes, map, change, kinds, edits, study)
% Four claims, each with its picture and a number that shows it
[demoFigure, slotOf] = fcn_INTERNAL_slots(demoAxes, 40);
tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(1));
fcn_INTERNAL_plotChange(tileAxes, change, 'actual', [1 2]);
lowest = min(map{1});
highest = max(map{1});
middle = mean(change.View(1:2));
fcn_INTERNAL_tileView(tileAxes, [middle-32 middle+32 lowest(2)-1 highest(2)+1]);
fcn_INTERNAL_tileTitle(tileAxes, 'A local change stays local', sprintf('one corner moved: %.1f%% of the skeleton is new (panel 2)', change.ChangedPercent));

tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(2));
fcn_INTERNAL_plotChange(tileAxes, kinds(3), 'both', [1.5 2.5]);
fcn_INTERNAL_tileView(tileAxes, kinds(3).View);
fcn_INTERNAL_tileTitle(tileAxes, 'Where it can reach is known first', 'pale red: predicted from the walls alone (panels 3, 4)');

tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(3) + [55 40 -60 -40]);
fcn_INTERNAL_plotEdits(tileAxes, edits, 9);
fcn_INTERNAL_tileTitle(tileAxes, 'No change was ever outside', sprintf('%d random edits, %d misses (panel 5)', numel(edits), nnz([edits.Nmissed])));

tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(4) + [58 40 -63 -40]);
fcn_INTERNAL_plotGrowth(tileAxes, study.Growth, 9);
fcn_INTERNAL_tileTitle(tileAxes, 'Large outlines gain most', 'work to update, against finding all again (panel 6)');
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
	['     ' which('script_demo_VSkel_locality')];
	'To open it, type:  edit script_demo_VSkel_locality';
	'';
	'Where can an edit change the skeleton (panel 3)?';
	'     loopsBefore = fcn_VSkel_loadTestShape(''rooms and hallways'', NumRooms=6);';
	'     loopsAfter = loopsBefore;  loopsAfter{1}(30,:) = loopsAfter{1}(30,:) + [0.3 -0.4];';
	'     [x, y] = meshgrid(0:0.25:90, -9:0.25:9);';
	'     canChange = fcn_VSkel_predictChange(loopsBefore, loopsAfter, [x(:) y(:)], FigNum=1);';
	'';
	'The update of panel 6 is a study''s prototype, not a function of the library:';
	'     Documents/Documentation_VertexSkeleton_research_locality.md, sections 6 to 8'};
fprintf(1, '\n');
fprintf(1, '%s\n', callLines{:});
fprintf(1, '\n');
end % Ends fcn_INTERNAL_printCalls
