%% script_demo_VSkel_timing
% Demo: what finding the vertex skeleton once, beforehand, buys in time.
% A robot drives through a field of bushes whose outlines come from a map
% made beforehand (as from aerial pictures). The mapped outlines are soft:
% the robot may push into a bush, but does not know how far until it
% tries. Each time it learns a new push depth, every bush near it must be
% shrunk by that depth to find where it can drive. Two ways are timed,
% live, on this computer:
%   (A) find each bush's skeleton again, then shrink it;
%   (B) reuse the skeletons found once when the map was made.
% The middle bush is a real one, traced from a photo
% (Images/SingleBush/SingleBush.jpg) and smoothed (test shape 'single
% bush'); the other eight are random lobed bushes (test shape 'random
% bush', seeds 1 to 8).
%
% How to run: first run script_demo_VSkel from the repo root (it puts
% this repo's folders on the path), then either choose this demo from its
% menu, or type:
%       script_demo_VSkel_timing
% To open it at a given panel (an explanation file names panels), set
% demoStartPanel first, for example:
%       demoStartPanel = 5; script_demo_VSkel_timing
%
% It shows its work in one figure of panels, with buttons along the bottom
% to go back and forward, and to play slower or faster
% (fcn_VSkel_demoPanels); the text at the top narrates each panel and gives
% "Panel 3 of 7, step 7 of 11". Before the figure opens it prints two
% lines to the Command Window, since finding the skeletons (twice: once for
% the map, once for the timing of way A) keeps MATLAB busy for several
% seconds. It plays by itself, then waits until the figure is closed.
% Colours: the bushes as mapped light gray with black outlines, the
% bushes after the push pale blue with dark blue edges, skeletons orange;
% white is the free space the robot may drive in. The robot is an icon
% only: its size plays no part (Q058 A).
% Times differ from computer to computer and run to run; the narration
% gives this run's times, and the ratio between the two ways is what
% matters.
% Explanation: Documents/Documentation_VSkel_DemoExplanation_timing.md
%
% This script was written on 2026_12_14 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v1.0 (2026-12-06)

% REVISION HISTORY:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - wrote the demo (VertexSkeleton W025; Sean's bush scenario, D034-D037)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - no dashed or dotted lines (they look like road stripes):
%   % the robot's way and way (A)'s time are solid lines
%   % (VertexSkeleton L009)

% TO-DO:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerPanel = 2.5;          % how long a still panel shows while playing
pushDepth = 0.2;                % the push depth the robot finds, in metres (Sean's example)
probeStep = 0.02;               % repeated probing: the depth grows by this much each time...
Nprobes = 20;                   % ...this many times (to 0.4 m)
bushSeeds = 1:8;                % seeds of the random lobed bushes
fieldSpacing = 3.4;             % distance between bush centers, in metres
originalGray = 0.93*[1 1 1];    % the bushes as mapped
robotX = -0.25;                 % the robot probes the middle bush from below, along x = robotX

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
goalText = sprintf('%s: timing: a robot probing a field of bushes; find the skeletons again, or reuse them?', demoLabel);

%% The field of bushes
% Nine bushes on a 3 x 3 grid: the real bush in the middle, at (0, 0); the
% eight random bushes around it, each moved a little from its grid point
% (by up to 0.2 m, from a fixed seed, so every run shows the same field)
realBushLoops = fcn_VSkel_loadTestShape('single bush');
[gridX, gridY] = meshgrid([-1 0 1]*fieldSpacing, [1 0 -1]*fieldSpacing);
gridCenters = [gridX(:) gridY(:)];
jitterStream = RandStream('mt19937ar', 'Seed', 2026);
fieldLoops = cell(1, size(gridCenters,1));
ith_random = 0;
for ith_bush = 1:size(gridCenters,1)
	if all(gridCenters(ith_bush,:)==0)
		fieldLoops{ith_bush} = realBushLoops{1};
		realBushIndex = ith_bush;
	else
		ith_random = ith_random + 1;
		randomBushLoops = fcn_VSkel_loadTestShape('random bush', Seed=bushSeeds(ith_random));
		shift = gridCenters(ith_bush,:) + 0.2*(2*rand(jitterStream,1,2) - 1);
		fieldLoops{ith_bush} = randomBushLoops{1} + shift;
	end
end
Nbushes = numel(fieldLoops);
Ncorners = sum(cellfun(@(oneLoop) size(oneLoop,1)-1, fieldLoops));

%% The photo of the real bush
% Read at every 8th pixel (enough for the screen, and quick to draw).
% Where it lies in metres was found when the outline was traced from it
% (VertexSkeleton W025): the x of its first and last column, the y of its
% first and last row.
photoFile = fullfile(fileparts(which('script_demo_VSkel')), 'Images', 'SingleBush', 'SingleBush.jpg');
if isfile(photoFile)
	bushPhoto = imread(photoFile);
	bushPhoto = bushPhoto(1:8:end, 1:8:end, :);
else
	bushPhoto = [];
end
photoXData = [-2.1196 2.4095];
photoYData = [1.3971 -1.6203];

%% The map, prepared once: every bush's skeleton, timed
fprintf(1, 'Timing demo: preparing the map, finding the skeletons of %.0f bushes (a few seconds)...\n', Nbushes);
fcn_VSkel_polytopeFindVertexSkeleton([0 0; 1 0; 1 1; 0 1; 0 0], FigNum=-1); % the first call also loads the functions: not timed
bushData = struct('Loop', {}, 'Cuts', {}, 'Skeleton', {});
mapSeconds = zeros(Nbushes,1);
for ith_bush = 1:Nbushes
	% A demo runs in the base workspace, where another demo may have left
	% a variable of the same name: start each structure fresh
	thisBush = struct();
	thisBush.Loop = fieldLoops{ith_bush};
	bushTimer = tic;
	[thisBush.Cuts, thisBush.Skeleton] = fcn_VSkel_polytopeFindVertexSkeleton(thisBush.Loop, FigNum=-1);
	mapSeconds(ith_bush) = toc(bushTimer);
	bushData(ith_bush) = thisBush;
end

%% Way (A): find each skeleton again, then shrink: one update, timed
% What a robot without the map's skeletons would do each time it learns a
% new push depth. It takes as long as making the map, so it is timed once,
% at the push depth the robot finds.
fprintf(1, 'Timing demo: updating every bush by way (A), finding each skeleton again (a few seconds)...\n');
wayATimer = tic;
for ith_bush = 1:Nbushes
	[againCuts, againSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(bushData(ith_bush).Loop, FigNum=-1);
	fcn_INTERNAL_shapeAtCut(againCuts, againSkeleton, pushDepth);
end
wayASeconds = toc(wayATimer);

%% Way (B): reuse the map's skeletons: each update, timed
% The same update by reuse: each bush's corners moved along their paths to
% the new depth. It is so quick that it is repeated, and the median taken.
fcn_INTERNAL_shapeAtCut(bushData(1).Cuts, bushData(1).Skeleton, pushDepth); % warm up: not timed
Nrepeats = 21;
repeatSeconds = zeros(Nrepeats,1);
for ith_repeat = 1:Nrepeats
	wayBTimer = tic;
	for ith_bush = 1:Nbushes
		fcn_INTERNAL_shapeAtCut(bushData(ith_bush).Cuts, bushData(ith_bush).Skeleton, pushDepth);
	end
	repeatSeconds(ith_repeat) = toc(wayBTimer);
end
wayBSeconds = median(repeatSeconds);
speedRatio = wayASeconds/wayBSeconds;

% Repeated probing: the depth grows by probeStep, Nprobes times; after each,
% every bush is updated by reuse (timed each time). Way (A) is not run
% again: each of its updates is taken as the one measured above.
probeDepths = (1:Nprobes)*probeStep;
probeSeconds = zeros(Nprobes,1);
for ith_bush = 1:Nbushes % one pass first, not timed, so the first timed update is not slowed by a cold start
	fcn_INTERNAL_shapeAtCut(bushData(ith_bush).Cuts, bushData(ith_bush).Skeleton, probeDepths(1));
end
for ith_probe = 1:Nprobes
	probeTimer = tic;
	for ith_bush = 1:Nbushes
		fcn_INTERNAL_shapeAtCut(bushData(ith_bush).Cuts, bushData(ith_bush).Skeleton, probeDepths(ith_probe));
	end
	probeSeconds(ith_probe) = toc(probeTimer);
end

% The robot's probe: the middle bush shrinking from 0 to the push depth
probeFrames = 0:probeStep:pushDepth;
robotStartY = fcn_INTERNAL_lowestCrossing(bushData(realBushIndex).Loop, robotX);

%% The panels
% Each panel: its narration (Lines), its number of steps, how long each
% step shows while playing, and the function that draws it from scratch.
fieldLimits = [-1.5 1.5 -1.5 1.5]*fieldSpacing;
updateLimits = fieldLimits + [0 0 0 3.4]; % room above the field for the box of times
probeLimits = [-1.6 1.9 -1.8 1.2];
panels = struct('Lines', {}, 'Nsteps', {}, 'Seconds', {}, 'DrawFcn', {});
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Goal: a robot drives through a field of bushes whose outlines were mapped beforehand (as from aerial pictures).';
	'The mapped outlines are soft: the robot may push into a bush, but does not know how far until it tries.';
	'Each time it learns a new push depth, every bush must be shrunk by that depth to find where it can drive.'}, ...
	1, secondsPerPanel+1, @(demoAxes, stepIndex) fcn_INTERNAL_drawField(demoAxes, bushData, NaN, false, ...
	[robotX robotStartY-0.55], originalGray, fieldLimits));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'The middle bush is a real one: its outline traced by colour from a photo (Sonny Baccam, Unsplash), scaled to 2.5 m wide,';
	sprintf('then smoothed by 10 cm (the small bays between leaves filled) and simplified: %.0f corners (test shape ''single bush'').', size(realBushLoops{1},1)-1);
	'The other eight are random lobed bushes, 48 corners each (test shape ''random bush'').'}, ...
	1, secondsPerPanel+1.5, @(demoAxes, stepIndex) fcn_INTERNAL_drawPhoto(demoAxes, bushPhoto, photoXData, photoYData, realBushLoops{1}));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('The map, prepared once: each bush''s vertex skeleton (orange) found beforehand, %.0f bushes with %.0f corners', Nbushes, Ncorners);
	sprintf('in all: %s on this computer. Each path is where a corner goes as the outline moves in:', fcn_INTERNAL_timeText(sum(mapSeconds)));
	'the skeleton holds every bush at every push depth.'}, ...
	1, secondsPerPanel+1.5, @(demoAxes, stepIndex) fcn_INTERNAL_drawField(demoAxes, bushData, NaN, true, [], originalGray, fieldLimits));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'The robot probes the middle bush: it pushes in from below, and finds it can go 0.2 m.';
	'The bush shrinks by the depth reached so far (pale blue), read straight from its skeleton.'}, ...
	numel(probeFrames), [0.45*ones(1,numel(probeFrames)-1) 1.5], ...
	@(demoAxes, stepIndex) fcn_INTERNAL_drawProbe(demoAxes, bushData, realBushIndex, probeFrames(stepIndex), robotX, robotStartY, originalGray, probeLimits));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Every bush updated to a push depth of %.1f m, timed two ways on this computer:', pushDepth)}, ...
	2, secondsPerPanel+1.5, @(demoAxes, stepIndex) fcn_INTERNAL_drawUpdate(demoAxes, bushData, pushDepth, stepIndex, ...
	wayASeconds, wayBSeconds, speedRatio, originalGray, updateLimits));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Repeated probing: the robot learns its push depth in %.0f steps of %.0f cm (to %.1f m); after each, every bush is updated.', Nprobes, 100*probeStep, Nprobes*probeStep);
	'Way (B) is timed at every step; way (A) is taken as the one update measured before, times the number of updates.'}, ...
	Nprobes, [0.3*ones(1,Nprobes-1) 2], @(demoAxes, stepIndex) fcn_INTERNAL_drawCumulative(demoAxes, stepIndex, wayASeconds, probeSeconds));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Summary: find each skeleton once, when the map is made; after that, any push depth is a reuse, here about %s times faster.', fcn_INTERNAL_ratioText(speedRatio));
	sprintf('Times change from computer to computer and run to run; the ratio is what matters. Shown: the field at the %.1f m push,', pushDepth);
	'with the skeletons that make it quick.'}, ...
	1, secondsPerPanel+1, @(demoAxes, stepIndex) fcn_INTERNAL_drawField(demoAxes, bushData, pushDepth, true, [], originalGray, fieldLimits));

%% Show the panels
% Plays them in order; the buttons along the bottom go back and forward
fcn_VSkel_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VSkel_timing', StartPanel=startPanel);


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

%% fcn_INTERNAL_shapeAtCut
function pieces = fcn_INTERNAL_shapeAtCut(cut_distance, vertexSkeleton, thisCut)
% The shape at the cut thisCut, by reuse: the pieces of the last depth
% that starts at or before thisCut, each corner moved along its path by
% the rest of the way. Each piece comes back as its moved corners and its
% loops (empty for a finished point). This is the whole of way (B).
thisDepth = find(cut_distance <= thisCut + 1E-12, 1, 'last');
depthPieces = vertexSkeleton(thisDepth).polytope;
pieces = struct('Vertices', cell(1,numel(depthPieces)), 'Loops', []);
for ith_piece = 1:numel(depthPieces)
	thisPiece = depthPieces(ith_piece);
	pieces(ith_piece).Vertices = thisPiece.Vertices + thisPiece.vector_direction_of_unit_cut*(thisCut - cut_distance(thisDepth));
	if ~isempty(thisPiece.Faces)
		pieces(ith_piece).Loops = fcn_VSkel_polytopeLoopsFromFaces(pieces(ith_piece).Vertices, thisPiece.Faces, FigNum=-1);
	end
end
end % Ends fcn_INTERNAL_shapeAtCut

%% fcn_INTERNAL_lowestCrossing
function crossingY = fcn_INTERNAL_lowestCrossing(closedLoop, xLine)
% The lowest y at which the vertical line x = xLine meets the loop: where
% the robot, coming from below, first touches the bush
crossingY = Inf;
for ith_edge = 1:size(closedLoop,1)-1
	edgeStart = closedLoop(ith_edge,:);
	edgeEnd = closedLoop(ith_edge+1,:);
	if (edgeStart(1)-xLine)*(edgeEnd(1)-xLine) <= 0 && edgeStart(1)~=edgeEnd(1)
		fraction = (xLine - edgeStart(1))/(edgeEnd(1) - edgeStart(1));
		crossingY = min(crossingY, edgeStart(2) + fraction*(edgeEnd(2) - edgeStart(2)));
	end
end
end % Ends fcn_INTERNAL_lowestCrossing

%% fcn_INTERNAL_drawField
function stepLines = fcn_INTERNAL_drawField(demoAxes, bushData, thisCut, flagSkeletons, robotPosition, originalGray, limits)
% The field: every bush as mapped (light gray, black outline); with
% flagSkeletons, every skeleton (orange); with a cut (not NaN), every bush
% at that cut (pale blue, dark blue edges); with a robot position, the
% robot's icon there, heading up
for ith_bush = 1:numel(bushData)
	fcn_INTERNAL_drawMapped(demoAxes, bushData(ith_bush).Loop, originalGray, 1==ith_bush);
end
if flagSkeletons
	for ith_bush = 1:numel(bushData)
		skeletonHandle = fcn_INTERNAL_drawSkeleton(demoAxes, bushData(ith_bush).Cuts, bushData(ith_bush).Skeleton);
		if 1==ith_bush
			set(skeletonHandle, 'HandleVisibility', 'on', 'DisplayName', 'Vertex skeleton');
		end
	end
end
if ~isnan(thisCut)
	for ith_bush = 1:numel(bushData)
		fcn_INTERNAL_drawShrunk(demoAxes, bushData(ith_bush), thisCut, 1==ith_bush);
	end
end
if ~isempty(robotPosition)
	fcn_INTERNAL_drawRobot(demoAxes, robotPosition);
end
fcn_INTERNAL_mapAxes(demoAxes, limits);
legend(demoAxes, 'Location', 'southoutside', 'NumColumns', 3);
stepLines = {};
end % Ends fcn_INTERNAL_drawField

%% fcn_INTERNAL_drawPhoto
function stepLines = fcn_INTERNAL_drawPhoto(demoAxes, bushPhoto, photoXData, photoYData, realBushLoop)
% The photo of the real bush, with its smoothed outline on top (white
% under black, so it shows on both light leaves and dark shade)
if isempty(bushPhoto)
	text(demoAxes, 0, 1.2, 'The photo Images/SingleBush/SingleBush.jpg was not found', 'HorizontalAlignment', 'center', 'Color', [0.8 0 0]);
else
	image(demoAxes, 'XData', photoXData, 'YData', photoYData, 'CData', bushPhoto, 'HandleVisibility', 'off');
end
plot(demoAxes, realBushLoop(:,1), realBushLoop(:,2), '-', 'Color', [1 1 1], 'LineWidth', 4, 'HandleVisibility', 'off');
plot(demoAxes, realBushLoop(:,1), realBushLoop(:,2), '-', 'Color', [0 0 0], 'LineWidth', 2, 'DisplayName', 'Smoothed outline (white under black)');
fcn_INTERNAL_mapAxes(demoAxes, [photoXData sort(photoYData)]);
legend(demoAxes, 'Location', 'southoutside', 'NumColumns', 3);
stepLines = {};
end % Ends fcn_INTERNAL_drawPhoto

%% fcn_INTERNAL_drawProbe
function stepLines = fcn_INTERNAL_drawProbe(demoAxes, bushData, probedIndex, thisDepth, robotX, robotStartY, originalGray, limits)
% The probe, close up: the bushes as mapped; the probed bush's skeleton,
% and the bush shrunk by the depth reached so far; the robot's icon at
% the depth reached, with its path so far
for ith_bush = 1:numel(bushData)
	fcn_INTERNAL_drawMapped(demoAxes, bushData(ith_bush).Loop, originalGray, ith_bush==probedIndex);
end
skeletonHandle = fcn_INTERNAL_drawSkeleton(demoAxes, bushData(probedIndex).Cuts, bushData(probedIndex).Skeleton);
set(skeletonHandle, 'HandleVisibility', 'on', 'DisplayName', 'Vertex skeleton');
if thisDepth > 0
	fcn_INTERNAL_drawShrunk(demoAxes, bushData(probedIndex), thisDepth, true);
end
plot(demoAxes, [robotX robotX], [limits(3) robotStartY+thisDepth], '-', 'Color', [0.75 0.1 0.1], 'LineWidth', 1.5, 'HandleVisibility', 'off');
fcn_INTERNAL_drawRobot(demoAxes, [robotX robotStartY+thisDepth-0.12]);
fcn_INTERNAL_mapAxes(demoAxes, limits);
legend(demoAxes, 'Location', 'southoutside', 'NumColumns', 3);
stepLines = {sprintf('Push depth reached so far: %.2f m', thisDepth)};
end % Ends fcn_INTERNAL_drawProbe

%% fcn_INTERNAL_drawUpdate
function stepLines = fcn_INTERNAL_drawUpdate(demoAxes, bushData, pushDepth, stepIndex, wayASeconds, wayBSeconds, speedRatio, originalGray, limits)
% Every bush at the push depth, and the two times in a box at the top:
% step 1 gives way (A), step 2 adds way (B) and the ratio
fcn_INTERNAL_drawField(demoAxes, bushData, pushDepth, false, [], originalGray, limits);
timeLines = {sprintf('(A) find each skeleton again, then shrink:  %s', fcn_INTERNAL_timeText(wayASeconds))};
stepLines = {sprintf('(A) find each bush''s skeleton again, then shrink it: %s for one update of the field.', fcn_INTERNAL_timeText(wayASeconds))};
if stepIndex >= 2
	timeLines{end+1} = sprintf('(B) reuse the map''s skeletons:  %s', fcn_INTERNAL_timeText(wayBSeconds));
	timeLines{end+1} = sprintf('(B) is about %s times faster', fcn_INTERNAL_ratioText(speedRatio));
	stepLines{end+1} = sprintf('(B) reuse the skeletons found when the map was made: %s, about %s times faster.', ...
		fcn_INTERNAL_timeText(wayBSeconds), fcn_INTERNAL_ratioText(speedRatio));
end
text(demoAxes, mean(limits(1:2)), limits(4)-0.15, timeLines, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
	'FontSize', 12, 'FontWeight', 'bold', ...
	'BackgroundColor', [1 1 1], 'EdgeColor', [0 0 0], 'Margin', 6);
end % Ends fcn_INTERNAL_drawUpdate

%% fcn_INTERNAL_drawCumulative
function stepLines = fcn_INTERNAL_drawCumulative(demoAxes, stepIndex, wayASeconds, probeSeconds)
% The total time after each update, both ways, on a log scale: way (A)
% red (the one measured update, times the number of updates), way (B)
% blue (measured at every update), up to update stepIndex
Nprobes = numel(probeSeconds);
updates = 1:stepIndex;
totalA = updates*wayASeconds;
totalB = cumsum(probeSeconds(updates))';
plot(demoAxes, updates, totalA, '-o', 'Color', [0.75 0.1 0.1], 'LineWidth', 2, 'MarkerFaceColor', [0.75 0.1 0.1], ...
	'DisplayName', '(A) find each skeleton again, then shrink (one measured update, times n)');
plot(demoAxes, updates, totalB, '-o', 'Color', [0 0.25 0.6], 'LineWidth', 2, 'MarkerFaceColor', [0 0.25 0.6], ...
	'DisplayName', '(B) reuse the map''s skeletons (measured at each update)');
set(demoAxes, 'YScale', 'log', 'XScale', 'linear', 'YDir', 'normal');
axis(demoAxes, 'normal');
allTimes = [Nprobes*wayASeconds; probeSeconds(:)];
set(demoAxes, 'XLim', [0 Nprobes+1], 'YLim', [10^floor(log10(min(allTimes))) 10^ceil(log10(Nprobes*wayASeconds))]);
grid(demoAxes, 'on');
xlabel(demoAxes, 'Number of updates of the field (one per probe)');
ylabel(demoAxes, 'Total time so far (s), log scale');
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'vertical');
if 1==stepIndex
	updateWord = 'update';
else
	updateWord = 'updates';
end
stepLines = {sprintf('After %.0f %s: (A) %s, (B) %s. Updates a second: (A) about %s, (B) about %s.', stepIndex, updateWord, ...
	fcn_INTERNAL_timeText(totalA(end)), fcn_INTERNAL_timeText(totalB(end)), ...
	fcn_INTERNAL_rateText(1/wayASeconds), fcn_INTERNAL_rateText(stepIndex/totalB(end)))};
end % Ends fcn_INTERNAL_drawCumulative

%% fcn_INTERNAL_drawMapped
function fcn_INTERNAL_drawMapped(demoAxes, closedLoop, originalGray, flagInLegend)
% One bush as mapped: its area light gray, its outline black
fillHandle = fill(demoAxes, closedLoop(:,1), closedLoop(:,2), originalGray, 'EdgeColor', 'none', 'HandleVisibility', 'off');
lineHandle = plot(demoAxes, closedLoop(:,1), closedLoop(:,2), '-', 'Color', [0 0 0], 'LineWidth', 1.5, 'HandleVisibility', 'off');
if flagInLegend
	set(fillHandle, 'HandleVisibility', 'on', 'DisplayName', 'Bush as mapped');
	set(lineHandle, 'HandleVisibility', 'on', 'DisplayName', 'Mapped outline');
end
end % Ends fcn_INTERNAL_drawMapped

%% fcn_INTERNAL_drawShrunk
function fcn_INTERNAL_drawShrunk(demoAxes, oneBush, thisCut, flagInLegend)
% One bush after a push of thisCut, from its skeleton: pieces with area
% pale blue with dark blue edges (2 points); a line segment is two edges
% pressed together, so twice as thick; a finished point a dark blue dot of
% that same width (Sean, D027)
edgeWidth = 2;
collapsedWidth = 2*edgeWidth;
edgeColor = [0 0.25 0.6];
pieces = fcn_INTERNAL_shapeAtCut(oneBush.Cuts, oneBush.Skeleton, thisCut);
for ith_piece = 1:numel(pieces)
	if isempty(pieces(ith_piece).Loops)
		plot(demoAxes, pieces(ith_piece).Vertices(:,1), pieces(ith_piece).Vertices(:,2), 'o', 'MarkerSize', collapsedWidth, ...
			'MarkerFaceColor', edgeColor, 'MarkerEdgeColor', 'none', 'HandleVisibility', 'off');
		continue
	end
	for ith_loop = 1:numel(pieces(ith_piece).Loops)
		thisLoop = pieces(ith_piece).Loops{ith_loop};
		if size(thisLoop,1) > 3
			fillHandle = fill(demoAxes, thisLoop(:,1), thisLoop(:,2), [0.7 0.82 0.95], 'EdgeColor', edgeColor, 'LineWidth', edgeWidth, ...
				'HandleVisibility', 'off');
			if flagInLegend
				set(fillHandle, 'HandleVisibility', 'on', 'DisplayName', 'Bush after the push');
				flagInLegend = false;
			end
		else
			plot(demoAxes, thisLoop(:,1), thisLoop(:,2), '-', 'Color', edgeColor, 'LineWidth', collapsedWidth, 'HandleVisibility', 'off');
		end
	end
end
end % Ends fcn_INTERNAL_drawShrunk

%% fcn_INTERNAL_drawSkeleton
function lineHandle = fcn_INTERNAL_drawSkeleton(demoAxes, cut_distance, vertexSkeleton)
% The path of every corner, from the start to the end, in orange, thin
% (1 point), as one line with NaN gaps so that it draws quickly; out of
% the legend until the caller names it
pathStarts = zeros(0,2);
pathEnds = zeros(0,2);
for ith_depth = 1:numel(cut_distance)-1
	stepThisDepth = cut_distance(ith_depth+1) - cut_distance(ith_depth);
	for ith_piece = 1:numel(vertexSkeleton(ith_depth).polytope)
		thisPiece = vertexSkeleton(ith_depth).polytope(ith_piece);
		pathStarts = [pathStarts; thisPiece.Vertices]; %#ok<AGROW>
		pathEnds = [pathEnds; thisPiece.Vertices + thisPiece.vector_direction_of_unit_cut*stepThisDepth]; %#ok<AGROW>
	end
end
xValues = [pathStarts(:,1) pathEnds(:,1) nan(size(pathStarts,1),1)]';
yValues = [pathStarts(:,2) pathEnds(:,2) nan(size(pathStarts,1),1)]';
lineHandle = plot(demoAxes, xValues(:), yValues(:), '-', 'Color', [0.9 0.4 0.1], 'LineWidth', 1, 'HandleVisibility', 'off');
end % Ends fcn_INTERNAL_drawSkeleton

%% fcn_INTERNAL_drawRobot
function fcn_INTERNAL_drawRobot(demoAxes, robotPosition)
% The robot's icon: a dark red disc with a white arrow pointing up (its
% heading). An icon only: its size plays no part (Q058 A).
iconRadius = 0.12;
angles = linspace(0, 2*pi, 40)';
fill(demoAxes, robotPosition(1) + iconRadius*cos(angles), robotPosition(2) + iconRadius*sin(angles), [0.75 0.1 0.1], ...
	'EdgeColor', [0.4 0 0], 'LineWidth', 1, 'DisplayName', 'Robot (icon only)');
arrowPoints = robotPosition + iconRadius*[-0.45 -0.4; 0 0.6; 0.45 -0.4];
fill(demoAxes, arrowPoints(:,1), arrowPoints(:,2), [1 1 1], 'EdgeColor', 'none', 'HandleVisibility', 'off');
end % Ends fcn_INTERNAL_drawRobot

%% fcn_INTERNAL_mapAxes
function fcn_INTERNAL_mapAxes(demoAxes, limits)
% Axes for a map: linear scales, y up, equal metres both ways, a grid.
% (The panel of total times uses a log scale; every map panel sets the
% scales back.)
set(demoAxes, 'XScale', 'linear', 'YScale', 'linear', 'YDir', 'normal');
axis(demoAxes, 'equal');
axis(demoAxes, limits);
grid(demoAxes, 'on');
xlabel(demoAxes, 'x (m)');
ylabel(demoAxes, 'y (m)');
end % Ends fcn_INTERNAL_mapAxes

%% fcn_INTERNAL_timeText
function timeText = fcn_INTERNAL_timeText(seconds)
% A time in seconds as text, in seconds or milliseconds, 2 or 3 figures
if seconds >= 0.1
	timeText = sprintf('%.2g s', seconds);
	if seconds >= 10
		timeText = sprintf('%.0f s', seconds);
	end
else
	timeText = sprintf('%.2g ms', 1000*seconds);
end
end % Ends fcn_INTERNAL_timeText

%% fcn_INTERNAL_ratioText
function ratioText = fcn_INTERNAL_ratioText(ratio)
% A large ratio rounded to 2 figures, with commas: 12,000
roundedRatio = round(ratio, 2-ceil(log10(ratio)));
ratioText = fcn_INTERNAL_withCommas(roundedRatio);
end % Ends fcn_INTERNAL_ratioText

%% fcn_INTERNAL_rateText
function rateText = fcn_INTERNAL_rateText(rate)
% Updates a second as text: 2 figures, with commas when large
if rate < 10
	rateText = sprintf('%.2g', rate);
else
	rateText = fcn_INTERNAL_withCommas(round(rate, 2-ceil(log10(rate))));
end
end % Ends fcn_INTERNAL_rateText

%% fcn_INTERNAL_withCommas
function numberText = fcn_INTERNAL_withCommas(wholeNumber)
% A whole number as text with commas between groups of three digits
digitsText = sprintf('%.0f', wholeNumber);
Ndigits = numel(digitsText);
firstGroup = mod(Ndigits-1, 3) + 1;
numberText = digitsText(1:firstGroup);
for ith_start = firstGroup+1:3:Ndigits
	numberText = [numberText ',' digitsText(ith_start:ith_start+2)]; %#ok<AGROW>
end
end % Ends fcn_INTERNAL_withCommas
