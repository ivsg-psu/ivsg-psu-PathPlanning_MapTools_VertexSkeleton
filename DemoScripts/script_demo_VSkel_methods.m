%% script_demo_VSkel_methods
% Demo: three ways to shrink a shape, compared on one floor plan:
%   (S) the vertex skeleton: found once, then reused at every cut (each
%       corner moved along its path);
%   (P) polybuffer, MATLAB's own polygon offset, from scratch at each cut
%       (with mitered corners, as the skeleton gives);
%   (I) an image: the shape drawn into pixels, then eroded with a disk of
%       the cut's radius at each cut (imerode), the "common way" the README
%       names.
% It compares what each gives at one cut (the image's pixel steps and its
% error in area), how the total time grows with the number of cuts (and
% where the lines cross), and what only the skeleton gives: the exact cut
% of every event. The shape is the library's 'showcase floor plan'.
%
% How to run: first run script_demo_VSkel from the repo root (it puts
% this repo's folders on the path), then either choose this demo from its
% menu, or type:
%       script_demo_VSkel_methods
% To open it at a given panel (an explanation file names panels), set
% demoStartPanel first, for example:
%       demoStartPanel = 4; script_demo_VSkel_methods
%
% It shows its work in one figure of panels, with buttons along the bottom
% to go back and forward, and to play slower or faster
% (fcn_VSkel_demoPanels); the text at the top narrates each panel and gives
% "Panel 3 of 6, step 2 of 3". Before the figure opens it prints one line
% to the Command Window, since the timing and the images keep MATLAB busy
% for several seconds. It plays by itself, then waits until the figure is
% closed. Colours: the original shape's area light gray with black walls,
% the skeleton orange, the shape at a cut by the skeleton pale blue with
% dark blue edges, polybuffer's dashed red, the image's pixels green.
% Way (I) needs the Image Processing Toolbox (imerode, strel); without it
% the image panel says so and the other panels play as usual.
% Times differ from computer to computer and run to run; the narration
% gives this run's times.
% Explanation: Documents/Documentation_VSkel_DemoExplanation_methods.md
%
% This script was written on 2026_12_14 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v1.0 (2026-12-06)

% REVISION HISTORY:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - wrote the demo (VertexSkeleton W025, demo 8; Q054 A, Q059 B)

% TO-DO:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerPanel = 2.5;          % how long a still panel shows while playing
compareCut = 1.0;               % the cut at which the three ways are compared, in metres
pixelSizes = [0.10 0.05 0.02];  % the image's pixel sizes, in metres
timingPixelSize = 0.05;         % the pixel size used for the timing of way (I)
NtimingCuts = 50;               % cuts timed for ways (S) and (P)
NerodeCuts = 10;                % cuts timed for way (I) (each erosion is slow)
originalGray = 0.93*[1 1 1];    % the original shape's area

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
goalText = sprintf('%s: three ways to shrink a shape: the skeleton, polybuffer, and an eroded image', demoLabel);

%% The shape and its skeleton
% A demo runs in the base workspace, where another demo may have left a
% variable of the same name: start each structure fresh
floorPlan = struct();
floorPlan.Loops = fcn_VSkel_loadTestShape('showcase floor plan');
floorPlan.Outline = polyshape(floorPlan.Loops{1}(1:end-1,:));
fprintf(1, 'Methods demo: timing the three ways and making the images (several seconds)...\n');
fcn_VSkel_polytopeFindVertexSkeleton(floorPlan.Loops, FigNum=-1); % the first call also loads the functions: not timed
skeletonTimer = tic;
[floorPlan.Cuts, floorPlan.Skeleton] = fcn_VSkel_polytopeFindVertexSkeleton(floorPlan.Loops, FigNum=-1);
skeletonSeconds = toc(skeletonTimer);
floorPlan.EventLines = fcn_INTERNAL_describeEvents(floorPlan.Cuts, floorPlan.Skeleton);
Nevents = numel(floorPlan.Cuts) - 1;

%% Way (S): reuse, and way (P): polybuffer, timed per cut
timingCuts = linspace(0, 0.99*floorPlan.Cuts(end), NtimingCuts);
fcn_INTERNAL_shapeAtCut(floorPlan.Cuts, floorPlan.Skeleton, timingCuts(2)); % warm up: not timed
fcn_INTERNAL_moveCorners(floorPlan.Cuts, floorPlan.Skeleton, timingCuts(2));
% Reuse, two ways: moving the corners only (the shape as corners and the
% edges between them, which the skeleton already lists), and also tracing
% the edges into closed loops, the form polybuffer gives
moveTimer = tic;
for ith_cut = 1:NtimingCuts
	fcn_INTERNAL_moveCorners(floorPlan.Cuts, floorPlan.Skeleton, timingCuts(ith_cut));
end
moveSeconds = toc(moveTimer)/NtimingCuts;
reuseTimer = tic;
for ith_cut = 1:NtimingCuts
	fcn_INTERNAL_shapeAtCut(floorPlan.Cuts, floorPlan.Skeleton, timingCuts(ith_cut));
end
reuseSeconds = toc(reuseTimer)/NtimingCuts;
polybuffer(floorPlan.Outline, -timingCuts(2), 'JointType', 'miter', 'MiterLimit', 1000); % warm up: not timed
bufferTimer = tic;
for ith_cut = 1:NtimingCuts
	polybuffer(floorPlan.Outline, -timingCuts(ith_cut), 'JointType', 'miter', 'MiterLimit', 1000);
end
bufferSeconds = toc(bufferTimer)/NtimingCuts;

% The areas at the compared cut: the skeleton's, and polybuffer's
skeletonArea = fcn_INTERNAL_areaOfPieces(fcn_INTERNAL_shapeAtCut(floorPlan.Cuts, floorPlan.Skeleton, compareCut));
bufferShape = polybuffer(floorPlan.Outline, -compareCut, 'JointType', 'miter', 'MiterLimit', 1000);
bufferArea = area(bufferShape);
% The rounded offset (polybuffer with round corners): the exact shape an
% eroded image tends to as its pixels shrink
roundArea = area(polybuffer(floorPlan.Outline, -compareCut, 'JointType', 'round'));

%% Way (I): the image, at each pixel size
% The shape is drawn into pixels with polyshape's isinterior (no toolbox
% needed), then eroded with a disk of the cut's radius (imerode and strel,
% from the Image Processing Toolbox). Each pixel size: the eroded image at
% the compared cut, its area and error, and the time of that one erosion.
flagHasImageToolbox = 2==exist('imerode','file') && 2==exist('strel','file') && license('test','image_toolbox');
imageData = struct('PixelSize', {}, 'XLimits', {}, 'YLimits', {}, 'Eroded', {}, 'Area', {}, 'ErrorPercent', {}, 'RoundErrorPercent', {}, 'ErodeSeconds', {});
rasterSeconds = NaN;
erodeSeconds = NaN;
if flagHasImageToolbox
	imerode(true(9), strel('disk', 2, 0)); % warm up: the first call also loads the functions, not timed
	for ith_size = 1:numel(pixelSizes)
		thisImage = struct();
		thisImage.PixelSize = pixelSizes(ith_size);
		[insideImage, xCenters, yCenters, thisRasterSeconds] = fcn_INTERNAL_rasterize(floorPlan.Outline, thisImage.PixelSize);
		thisImage.XLimits = xCenters([1 end]);
		thisImage.YLimits = yCenters([1 end]);
		erodeTimer = tic;
		thisImage.Eroded = imerode(insideImage, strel('disk', round(compareCut/thisImage.PixelSize), 0));
		thisImage.ErodeSeconds = toc(erodeTimer);
		thisImage.Area = sum(thisImage.Eroded(:))*thisImage.PixelSize^2;
		thisImage.ErrorPercent = 100*(thisImage.Area - skeletonArea)/skeletonArea;
		thisImage.RoundErrorPercent = 100*(thisImage.Area - roundArea)/roundArea;
		imageData(ith_size) = thisImage;
		if thisImage.PixelSize == timingPixelSize
			% Way (I)'s timing: drawing the image once, then one erosion per
			% cut, at NerodeCuts cuts spread over the skeleton's range
			rasterSeconds = thisRasterSeconds;
			erodeCuts = linspace(0.1, 0.99*floorPlan.Cuts(end), NerodeCuts);
			erodeTimer = tic;
			for ith_cut = 1:NerodeCuts
				imerode(insideImage, strel('disk', max(1, round(erodeCuts(ith_cut)/thisImage.PixelSize)), 0));
			end
			erodeSeconds = toc(erodeTimer)/NerodeCuts;
		end
	end
end

% Where the lines of total time cross: the number of cuts after which the
% skeleton, found once, has cost less in all than each other way
breakEvenMove = fcn_INTERNAL_breakEven(skeletonSeconds, moveSeconds, 0, bufferSeconds);
breakEvenBuffer = fcn_INTERNAL_breakEven(skeletonSeconds, reuseSeconds, 0, bufferSeconds);
breakEvenImage = fcn_INTERNAL_breakEven(skeletonSeconds, reuseSeconds, rasterSeconds, erodeSeconds);

%% The panels
% Each panel: its narration (Lines), its number of steps, how long each
% step shows while playing, and the function that draws it from scratch.
panels = struct('Lines', {}, 'Nsteps', {}, 'Seconds', {}, 'DrawFcn', {});
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Goal: three ways to get a shape shrunk by a cut: (S) find the vertex skeleton once, then move each corner along its path;';
	'(P) polybuffer, MATLAB''s polygon offset, from scratch at each cut; (I) draw the shape into pixels and erode the image.';
	sprintf('The shape: the library''s ''showcase floor plan'', 20 x 14 m, %.0f corners, %.0f events; its skeleton in orange.', size(floorPlan.Loops{1},1)-1, Nevents)}, ...
	1, secondsPerPanel+1.5, @(demoAxes, stepIndex) fcn_INTERNAL_drawPlan(demoAxes, floorPlan, originalGray, NaN, false));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('(S) and (P) at a cut of %.1f m: the skeleton''s shape (pale blue) and polybuffer''s (dashed red) lie on top of each other:', compareCut);
	sprintf('areas %.6f and %.6f m^2, a difference of %.1g m^2. Both keep the corners sharp (mitered).', skeletonArea, bufferArea, abs(skeletonArea - bufferArea))}, ...
	1, secondsPerPanel+2, @(demoAxes, stepIndex) fcn_INTERNAL_drawPlan(demoAxes, floorPlan, originalGray, compareCut, true, bufferShape));
if flagHasImageToolbox
	panels(end+1) = fcn_INTERNAL_panel( ...
		{sprintf('(I) the image, eroded by a disk of radius %.1f m (green pixels), at three pixel sizes; the skeleton''s shape in blue edges.', compareCut);
		'A disk keeps every point at least the cut from every wall: the ROUNDED offset, which bulges past the skeleton''s sharp (mitered)';
		sprintf('corners where walls meet inward. Exact areas: mitered %.3f m^2, rounded %.3f m^2 (polybuffer with round corners).', skeletonArea, roundArea)}, ...
		numel(imageData), secondsPerPanel+1.5, @(demoAxes, stepIndex) fcn_INTERNAL_drawImage(demoAxes, floorPlan, originalGray, compareCut, imageData(stepIndex)));
else
	panels(end+1) = fcn_INTERNAL_panel( ...
		{'(I) the image way needs the Image Processing Toolbox (imerode, strel), which this MATLAB does not have:';
		'it is left out here. The other panels compare (S) and (P).'}, ...
		1, secondsPerPanel+1, @(demoAxes, stepIndex) fcn_INTERNAL_drawPlan(demoAxes, floorPlan, originalGray, NaN, false));
end
panels(end+1) = fcn_INTERNAL_panel( ...
	fcn_INTERNAL_timeLines(skeletonSeconds, moveSeconds, reuseSeconds, bufferSeconds, rasterSeconds, erodeSeconds, ...
	breakEvenMove, breakEvenBuffer, breakEvenImage, timingPixelSize), ...
	1, secondsPerPanel+5, @(demoAxes, stepIndex) fcn_INTERNAL_drawTotals(demoAxes, skeletonSeconds, moveSeconds, reuseSeconds, bufferSeconds, ...
	rasterSeconds, erodeSeconds, [breakEvenMove breakEvenBuffer breakEvenImage]));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'What only the skeleton gives: the exact cut of every event (a corridor closing, the shape splitting, a piece vanishing),';
	'found once. Polybuffer and the image answer "what is the shape at cut c?"; to find an event they must search over c.'}, ...
	Nevents, 1.6, @(demoAxes, stepIndex) fcn_INTERNAL_drawEvent(demoAxes, floorPlan, originalGray, stepIndex));
panels(end+1) = fcn_INTERNAL_panel( ...
	fcn_INTERNAL_summaryLines(flagHasImageToolbox, imageData, breakEvenMove, breakEvenBuffer), ...
	1, secondsPerPanel+1, @(demoAxes, stepIndex) fcn_INTERNAL_drawPlan(demoAxes, floorPlan, originalGray, compareCut, true, []));

%% Show the panels
% Plays them in order; the buttons along the bottom go back and forward
fcn_VSkel_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VSkel_methods', StartPanel=startPanel);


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
% loops (empty for a finished point). This is the whole of way (S) after
% the skeleton is found.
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

%% fcn_INTERNAL_moveCorners
function movedCorners = fcn_INTERNAL_moveCorners(cut_distance, vertexSkeleton, thisCut)
% The shape at the cut thisCut, by reuse, as corners only: each piece's
% corners moved along their paths (its edges are the skeleton's Faces
% list, unchanged). The cheapest form of way (S).
thisDepth = find(cut_distance <= thisCut + 1E-12, 1, 'last');
depthPieces = vertexSkeleton(thisDepth).polytope;
movedCorners = cell(1, numel(depthPieces));
for ith_piece = 1:numel(depthPieces)
	movedCorners{ith_piece} = depthPieces(ith_piece).Vertices + depthPieces(ith_piece).vector_direction_of_unit_cut*(thisCut - cut_distance(thisDepth));
end
end % Ends fcn_INTERNAL_moveCorners

%% fcn_INTERNAL_areaOfPieces
function totalArea = fcn_INTERNAL_areaOfPieces(pieces)
% The area of the shape at a cut: the signed areas of all its loops
% (outer loops counter-clockwise count plus, holes clockwise count minus)
totalArea = 0;
for ith_piece = 1:numel(pieces)
	for ith_loop = 1:numel(pieces(ith_piece).Loops)
		thisLoop = pieces(ith_piece).Loops{ith_loop};
		totalArea = totalArea + 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
	end
end
end % Ends fcn_INTERNAL_areaOfPieces

%% fcn_INTERNAL_rasterize
function [insideImage, xCenters, yCenters, rasterSeconds] = fcn_INTERNAL_rasterize(outline, pixelSize)
% The shape drawn into pixels: true where a pixel's center is inside.
% A margin of one metre all round keeps the shape off the image's edge.
[xLimits, yLimits] = boundingbox(outline);
xCenters = xLimits(1)-1:pixelSize:xLimits(2)+1;
yCenters = yLimits(1)-1:pixelSize:yLimits(2)+1;
rasterTimer = tic;
[xGrid, yGrid] = meshgrid(xCenters, yCenters);
insideImage = reshape(isinterior(outline, xGrid(:), yGrid(:)), size(xGrid));
rasterSeconds = toc(rasterTimer);
end % Ends fcn_INTERNAL_rasterize

%% fcn_INTERNAL_timeLines
function timeLines = fcn_INTERNAL_timeLines(skeletonSeconds, moveSeconds, reuseSeconds, bufferSeconds, rasterSeconds, erodeSeconds, ...
	breakEvenMove, breakEvenBuffer, breakEvenImage, timingPixelSize)
% The narration of the panel of total times, from this run's measurements
timeLines = {sprintf('(S) skeleton once: %s, then per cut %s (corners) or %s (also traced into loops, as polybuffer gives them);', ...
	fcn_INTERNAL_timeText(skeletonSeconds), fcn_INTERNAL_timeText(moveSeconds), fcn_INTERNAL_timeText(reuseSeconds));
	sprintf('(P) polybuffer: %s per cut', fcn_INTERNAL_timeText(bufferSeconds))};
if ~isnan(erodeSeconds)
	timeLines{2} = sprintf('%s; (I) image (%.2f m pixels): %s once, then %s per erosion. Measured on this computer.', timeLines{2}, ...
		timingPixelSize, fcn_INTERNAL_timeText(rasterSeconds), fcn_INTERNAL_timeText(erodeSeconds));
else
	timeLines{2} = [timeLines{2} '. Measured on this computer.'];
end
timeLines{end+1} = sprintf('(S) has cost less in all than (P): %s (corners only), %s (with loops)', ...
	fcn_INTERNAL_crossText(breakEvenMove), fcn_INTERNAL_crossText(breakEvenBuffer));
if ~isnan(erodeSeconds)
	timeLines{end} = sprintf('%s; than (I): %s.', timeLines{end}, fcn_INTERNAL_crossText(breakEvenImage));
else
	timeLines{end} = [timeLines{end} '.'];
end
end % Ends fcn_INTERNAL_timeLines

%% fcn_INTERNAL_breakEven
function breakEven = fcn_INTERNAL_breakEven(onceSkeleton, perCutSkeleton, onceOther, perCutOther)
% The number of cuts after which the skeleton's total time (once plus per
% cut) is less than another way's: 1 if it is less from the first cut,
% Inf if it never is, NaN if the other way was not measured
if isnan(onceOther) || isnan(perCutOther)
	breakEven = NaN;
elseif onceSkeleton + perCutSkeleton <= onceOther + perCutOther
	breakEven = 1;
elseif perCutSkeleton >= perCutOther
	breakEven = Inf;
else
	breakEven = (onceSkeleton - onceOther)/(perCutOther - perCutSkeleton);
end
end % Ends fcn_INTERNAL_breakEven

%% fcn_INTERNAL_crossText
function crossText = fcn_INTERNAL_crossText(breakEven)
% Where two lines of total time cross, as text
if isnan(breakEven)
	crossText = 'not measured';
elseif isinf(breakEven)
	crossText = 'never, on this run';
elseif breakEven <= 1
	crossText = 'from the first cut';
elseif breakEven < 10
	crossText = sprintf('from cut %.0f on', ceil(breakEven));
else
	crossText = sprintf('after about %s cuts', fcn_INTERNAL_roundText(breakEven));
end
end % Ends fcn_INTERNAL_crossText

%% fcn_INTERNAL_summaryLines
function summaryLines = fcn_INTERNAL_summaryLines(flagHasImageToolbox, imageData, breakEvenMove, breakEvenBuffer)
% The narration of the summary, from this run's measurements
summaryLines = {'Summary: the skeleton and polybuffer give the same exact (mitered) shape.'};
if flagHasImageToolbox
	summaryLines{1} = sprintf('%s The image gives the rounded shape, off by its pixels (%+.1f%% to %+.1f%%), slowest per cut.', ...
		summaryLines{1}, imageData(1).RoundErrorPercent, imageData(end).RoundErrorPercent);
end
summaryLines{end+1} = sprintf('On time alone, (S) passes (P) %s (corners only), %s (with loops): for fewer cuts, polybuffer is quicker.', ...
	fcn_INTERNAL_crossText(breakEvenMove), fcn_INTERNAL_crossText(breakEvenBuffer));
summaryLines{end+1} = 'What only the skeleton gives: every event''s exact cut and every corner''s path, found once (demos 1 to 7).';
end % Ends fcn_INTERNAL_summaryLines

%% fcn_INTERNAL_drawPlan
function stepLines = fcn_INTERNAL_drawPlan(demoAxes, floorPlan, originalGray, thisCut, flagShrunk, bufferShape)
% The floor plan: its area light gray, its walls black, its skeleton
% orange; with a cut (not NaN), the skeleton's shape at that cut (pale
% blue, dark blue edges); with bufferShape, polybuffer's shape at that
% cut, dashed red, on top
fcn_INTERNAL_drawOriginal(demoAxes, floorPlan, originalGray);
if flagShrunk && ~isnan(thisCut)
	fcn_INTERNAL_drawShrunk(demoAxes, floorPlan, thisCut, true);
end
if nargin >= 6 && ~isempty(bufferShape)
	fcn_INTERNAL_drawBuffer(demoAxes, bufferShape);
end
fcn_INTERNAL_mapAxes(demoAxes, floorPlan.Loops);
legend(demoAxes, 'Location', 'southoutside', 'NumColumns', 3);
stepLines = {};
end % Ends fcn_INTERNAL_drawPlan

%% fcn_INTERNAL_drawImage
function stepLines = fcn_INTERNAL_drawImage(demoAxes, floorPlan, originalGray, compareCut, oneImage)
% The image way at one pixel size: the eroded image's pixels green (half
% see-through), over the floor plan, with the skeleton's shape at the same
% cut as dark blue edges on top
fill(demoAxes, floorPlan.Loops{1}(:,1), floorPlan.Loops{1}(:,2), originalGray, 'EdgeColor', 'none', 'DisplayName', 'Original shape');
pixelColors = repmat(reshape([0.2 0.62 0.25], 1, 1, 3), size(oneImage.Eroded,1), size(oneImage.Eroded,2));
image(demoAxes, 'XData', oneImage.XLimits, 'YData', oneImage.YLimits, 'CData', pixelColors, ...
	'AlphaData', 0.6*double(oneImage.Eroded), 'HandleVisibility', 'off');
plot(demoAxes, NaN, NaN, 's', 'MarkerSize', 10, 'MarkerFaceColor', [0.2 0.62 0.25], 'MarkerEdgeColor', 'none', ...
	'DisplayName', 'Image, eroded (green pixels)');
plot(demoAxes, floorPlan.Loops{1}(:,1), floorPlan.Loops{1}(:,2), '-', 'Color', [0 0 0], 'LineWidth', 2, 'DisplayName', 'Walls');
pieces = fcn_INTERNAL_shapeAtCut(floorPlan.Cuts, floorPlan.Skeleton, compareCut);
flagInLegend = true;
for ith_piece = 1:numel(pieces)
	for ith_loop = 1:numel(pieces(ith_piece).Loops)
		thisLoop = pieces(ith_piece).Loops{ith_loop};
		lineHandle = plot(demoAxes, thisLoop(:,1), thisLoop(:,2), '-', 'Color', [0 0.25 0.6], 'LineWidth', 2, 'HandleVisibility', 'off');
		if flagInLegend
			set(lineHandle, 'HandleVisibility', 'on', 'DisplayName', 'Skeleton''s shape at the cut');
			flagInLegend = false;
		end
	end
end
fcn_INTERNAL_mapAxes(demoAxes, floorPlan.Loops);
legend(demoAxes, 'Location', 'southoutside', 'NumColumns', 2);
stepLines = {sprintf('Pixels %.2f m: area %.3f m^2, %+.1f%% from the mitered area, %+.1f%% from the rounded one; this one erosion took %s.', ...
	oneImage.PixelSize, oneImage.Area, oneImage.ErrorPercent, oneImage.RoundErrorPercent, fcn_INTERNAL_timeText(oneImage.ErodeSeconds))};
end % Ends fcn_INTERNAL_drawImage

%% fcn_INTERNAL_drawTotals
function stepLines = fcn_INTERNAL_drawTotals(demoAxes, skeletonSeconds, moveSeconds, reuseSeconds, bufferSeconds, rasterSeconds, erodeSeconds, breakEvens)
% Total time against the number of cuts, log-log: (S) the skeleton once
% plus reuse per cut, corners only (solid) and with loops (dash-dot); (P)
% polybuffer per cut; (I) the image once plus one erosion per cut. Lines
% from this run's measured times; a circle where an (S) line crosses
% another way's (breakEvens: corners only against P, with loops against
% P, with loops against I).
Ncuts = logspace(0, 5, 200);
totalMove = skeletonSeconds + Ncuts*moveSeconds;
totalS = skeletonSeconds + Ncuts*reuseSeconds;
totalP = Ncuts*bufferSeconds;
plot(demoAxes, Ncuts, totalMove, '-', 'Color', [0 0.25 0.6], 'LineWidth', 2.5, 'DisplayName', '(S) skeleton once, then move the corners');
plot(demoAxes, Ncuts, totalS, '-.', 'Color', [0.35 0.55 0.85], 'LineWidth', 2.5, 'DisplayName', '(S) skeleton once, then corners and loops');
plot(demoAxes, Ncuts, totalP, '--', 'Color', [0.85 0 0], 'LineWidth', 2.5, 'DisplayName', '(P) polybuffer at each cut');
allTotals = [totalMove totalS totalP];
if ~isnan(erodeSeconds)
	totalI = rasterSeconds + Ncuts*erodeSeconds;
	plot(demoAxes, Ncuts, totalI, ':', 'Color', [0.2 0.62 0.25], 'LineWidth', 2.5, 'DisplayName', '(I) image once, then erode at each cut');
	allTotals = [allTotals totalI];
end
perCutSeconds = [moveSeconds reuseSeconds reuseSeconds];
for ith_point = 1:numel(breakEvens)
	thisPoint = breakEvens(ith_point);
	if isfinite(thisPoint) && thisPoint > 1 && thisPoint <= Ncuts(end)
		pointTime = skeletonSeconds + thisPoint*perCutSeconds(ith_point);
		plot(demoAxes, thisPoint, pointTime, 'o', 'MarkerSize', 12, 'LineWidth', 2, 'Color', [0 0 0], 'HandleVisibility', 'off');
		text(demoAxes, thisPoint, pointTime, sprintf('  about %s cuts', fcn_INTERNAL_roundText(thisPoint)), 'VerticalAlignment', 'top', 'FontSize', 11);
	end
end
set(demoAxes, 'XScale', 'log', 'YScale', 'log', 'YDir', 'normal');
axis(demoAxes, 'normal');
set(demoAxes, 'XLim', Ncuts([1 end]), 'YLim', [10^floor(log10(min(allTotals))) 10^ceil(log10(max(allTotals)))]);
grid(demoAxes, 'on');
xlabel(demoAxes, 'Number of cuts asked for');
ylabel(demoAxes, 'Total time (s), log scale');
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'vertical');
stepLines = {};
end % Ends fcn_INTERNAL_drawTotals

%% fcn_INTERNAL_drawEvent
function stepLines = fcn_INTERNAL_drawEvent(demoAxes, floorPlan, originalGray, eventIndex)
% One event of the skeleton: the shape at the cut of each earlier event as
% thin light blue outlines, and at this event's cut in pale blue with dark
% blue edges; the event's cut and what happened, in the narration
fcn_INTERNAL_drawOriginal(demoAxes, floorPlan, originalGray);
for ith_event = 1:eventIndex-1
	pieces = fcn_INTERNAL_shapeAtCut(floorPlan.Cuts, floorPlan.Skeleton, floorPlan.Cuts(ith_event+1));
	for ith_piece = 1:numel(pieces)
		for ith_loop = 1:numel(pieces(ith_piece).Loops)
			thisLoop = pieces(ith_piece).Loops{ith_loop};
			plot(demoAxes, thisLoop(:,1), thisLoop(:,2), '-', 'Color', [0.55 0.7 0.9], 'LineWidth', 1, 'HandleVisibility', 'off');
		end
	end
end
fcn_INTERNAL_drawShrunk(demoAxes, floorPlan, floorPlan.Cuts(eventIndex+1), true);
fcn_INTERNAL_mapAxes(demoAxes, floorPlan.Loops);
legend(demoAxes, 'Location', 'southoutside', 'NumColumns', 3);
stepLines = {sprintf('Event %.0f of %.0f, at a cut of exactly %.4f m: %s', eventIndex, numel(floorPlan.Cuts)-1, ...
	floorPlan.Cuts(eventIndex+1), floorPlan.EventLines{eventIndex})};
end % Ends fcn_INTERNAL_drawEvent

%% fcn_INTERNAL_drawOriginal
function fcn_INTERNAL_drawOriginal(demoAxes, floorPlan, originalGray)
% The original shape: its area light gray, its skeleton orange (thin), its
% walls black
fill(demoAxes, floorPlan.Loops{1}(:,1), floorPlan.Loops{1}(:,2), originalGray, 'EdgeColor', 'none', 'DisplayName', 'Original shape');
skeletonHandle = fcn_INTERNAL_drawSkeleton(demoAxes, floorPlan.Cuts, floorPlan.Skeleton);
set(skeletonHandle, 'HandleVisibility', 'on', 'DisplayName', 'Vertex skeleton');
plot(demoAxes, floorPlan.Loops{1}(:,1), floorPlan.Loops{1}(:,2), '-', 'Color', [0 0 0], 'LineWidth', 2, 'DisplayName', 'Walls');
end % Ends fcn_INTERNAL_drawOriginal

%% fcn_INTERNAL_drawShrunk
function fcn_INTERNAL_drawShrunk(demoAxes, floorPlan, thisCut, flagInLegend)
% The shape at the cut thisCut, from the skeleton: pieces with area pale
% blue with dark blue edges (3 points); a line segment is two edges
% pressed together, so twice as thick; a finished point a dark blue dot of
% that same width (Sean, D027)
edgeWidth = 3;
collapsedWidth = 2*edgeWidth;
edgeColor = [0 0.25 0.6];
pieces = fcn_INTERNAL_shapeAtCut(floorPlan.Cuts, floorPlan.Skeleton, thisCut);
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
				set(fillHandle, 'HandleVisibility', 'on', 'DisplayName', sprintf('(S) skeleton''s shape at %.2f m', thisCut));
				flagInLegend = false;
			end
		else
			plot(demoAxes, thisLoop(:,1), thisLoop(:,2), '-', 'Color', edgeColor, 'LineWidth', collapsedWidth, 'HandleVisibility', 'off');
		end
	end
end
end % Ends fcn_INTERNAL_drawShrunk

%% fcn_INTERNAL_drawBuffer
function fcn_INTERNAL_drawBuffer(demoAxes, bufferShape)
% Polybuffer's shape: each of its boundaries dashed red, on top
[xValues, yValues] = boundary(bufferShape);
plot(demoAxes, xValues, yValues, '--', 'Color', [0.85 0 0], 'LineWidth', 2, 'DisplayName', '(P) polybuffer''s shape');
end % Ends fcn_INTERNAL_drawBuffer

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

%% fcn_INTERNAL_mapAxes
function fcn_INTERNAL_mapAxes(demoAxes, shapeLoops)
% Axes for a map: linear scales, y up, equal metres both ways, a grid, and
% a margin of one metre round the shape. (The panel of total times uses
% log scales; every map panel sets the scales back.)
allPoints = vertcat(shapeLoops{:});
set(demoAxes, 'XScale', 'linear', 'YScale', 'linear', 'YDir', 'normal');
axis(demoAxes, 'equal');
axis(demoAxes, [min(allPoints(:,1))-1 max(allPoints(:,1))+1 min(allPoints(:,2))-1 max(allPoints(:,2))+1]);
grid(demoAxes, 'on');
xlabel(demoAxes, 'x (m)');
ylabel(demoAxes, 'y (m)');
end % Ends fcn_INTERNAL_mapAxes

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

%% fcn_INTERNAL_timeText
function timeText = fcn_INTERNAL_timeText(seconds)
% A time in seconds as text, in seconds or milliseconds, 2 figures
if seconds >= 0.1
	timeText = sprintf('%.2g s', seconds);
elseif seconds >= 0.01
	timeText = sprintf('%.0f ms', 1000*seconds);
else
	timeText = sprintf('%.2g ms', 1000*seconds);
end
end % Ends fcn_INTERNAL_timeText

%% fcn_INTERNAL_roundText
function numberText = fcn_INTERNAL_roundText(value)
% A count rounded to 2 figures, as text with commas between groups of
% three digits: 1,200
roundedValue = round(value, 2-ceil(log10(max(value,1))));
digitsText = sprintf('%.0f', roundedValue);
Ndigits = numel(digitsText);
firstGroup = mod(Ndigits-1, 3) + 1;
numberText = digitsText(1:firstGroup);
for ith_start = firstGroup+1:3:Ndigits
	numberText = [numberText ',' digitsText(ith_start:ith_start+2)]; %#ok<AGROW>
end
end % Ends fcn_INTERNAL_roundText
