%% script_demo_VSkel_methods
% Demo: four questions about shrinking a shape by a cut, asked of three
% ways to do it:
%   (S) the vertex skeleton: found once and stored, then read at every
%       cut. Stored means: for each stretch of cut between two events,
%       the corners chained into closed loops once, with each corner's
%       direction of travel, so that the shape at any cut is one
%       multiply-add (corners + directions times the cut);
%   (P) polybuffer, MATLAB's own polygon offset, from scratch at each cut
%       (with mitered corners, as the skeleton gives);
%   (E) an image: the shape drawn into pixels, then eroded with a disk of
%       the cut's radius (imerode).
% The questions (Sean Brennan, 2026-12-14, T009):
%   1. Do they give the same shape? (area is the measure)
%   2. With no pre-computing, which is faster, (S) or (P)?
%   3. With the skeleton found beforehand (a mapped site), which is faster?
%   4. Which finds the cut where the shape first splits in two?
% Each is asked on two shapes: the library's 'showcase floor plan' (straight
% walls) and its 'single bush' (traced from a photo, demo 7).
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
% dark blue edges, polybuffer's dashed red, the pixels where the image
% differs from the skeleton's shape magenta.
% Way (E) needs the Image Processing Toolbox (imerode, strel); without it
% panel 2 says so and compares (S) and (P) only.
% Times differ from computer to computer and run to run: short times are
% medians over repeats, and the narration reads ratios, from this run.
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
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - rebuilt around four questions, each on the floor plan and the bush
%   (T009 review, D038; Q067 A; Q068 B: two forms of the skeleton's
%   answer, closed outlines and corners plus edge list)
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - one stored form of the skeleton, its loops chained once per stretch
%   between events, so a cut is one multiply-add (Q069 A); question 3
%   adds the skeleton given beforehand (a map handed to the robot) to
%   the pay-back plots, each step named by its shape; the summary is a
%   picture in tiles, not a table (T009b review, D039, Q070 A)

% TO-DO:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerPanel = 2.5;          % how long a still panel shows while playing
shapeNames  = {'showcase floor plan', 'single bush'}; % every question is asked on these two
shapeLabels = {'Floor plan', 'Single bush'};
compareCuts = [1.0 0.2];        % the cut for question 1, per shape, in metres (0.2 m: demo 7's push depth)
pixelSize = 0.02;               % the image's pixel size, in metres
NtimingCuts = 50;               % cuts timed per shape for (S) and (P)
NscanCuts = 200;                % polybuffer's search for a split: first this many evenly spaced cuts,
splitTolerance = 1e-6;          % then halving the gap until the split's cut is known to this, in metres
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
goalText = sprintf('%s: four questions for the skeleton, polybuffer and an eroded image', demoLabel);

%% Measure everything, on both shapes
% A demo runs in the base workspace, where another demo may have left a
% variable of the same name: start each structure fresh
fprintf(1, 'Methods demo: timing the skeleton, polybuffer and an eroded image on two shapes (about 15 s)...\n');
flagHasImageToolbox = 2==exist('imerode','file') && 2==exist('strel','file') && license('test','image_toolbox');
if flagHasImageToolbox
	imerode(true(9), strel('disk', 2, 0)); % warm up: the first call also loads the functions, not timed
end
for ith_shape = 1:numel(shapeNames)
	oneShape = fcn_INTERNAL_measureShape(shapeNames{ith_shape}, shapeLabels{ith_shape}, compareCuts(ith_shape), ...
		pixelSize, NtimingCuts, NscanCuts, splitTolerance, flagHasImageToolbox);
	if 1==ith_shape
		shapes = oneShape;
	else
		shapes(ith_shape) = oneShape;
	end
end

%% The panels
% Each panel: its narration (Lines), its number of steps, how long each
% step shows while playing, and the function that draws it from scratch.
Nshapes = numel(shapes);
panels = struct('Lines', {}, 'Nsteps', {}, 'Seconds', {}, 'DrawFcn', {});
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Goal: four questions for (S) the vertex skeleton, (P) polybuffer (MATLAB''s polygon offset) and (E) an eroded image:';
	'1. Same shape?  2. Faster with no pre-computing?  3. Faster when the skeleton was found beforehand, as for a mapped site?';
	'4. Which finds the cut where the shape splits in two?  Each asked on a floor plan (straight walls) and a traced bush.'}, ...
	Nshapes, secondsPerPanel+1.5, @(demoAxes, stepIndex) fcn_INTERNAL_drawGoal(demoAxes, shapes(stepIndex), originalGray));
sameLines = {'1. Same shape? (S) the skeleton''s shape pale blue, (P) polybuffer''s dashed red, and on top in magenta the pixels where';
	sprintf('(E), the image (%.2f m pixels) eroded by a disk, differs from (S). (S) and (P) keep corners sharp (mitered); a disk rounds', pixelSize);
	'them (the ROUNDED offset): magenta where walls meet inward; and the pixels'' steps leave a thin magenta strip along the edges.'};
if ~flagHasImageToolbox
	sameLines{3} = '(E) needs the Image Processing Toolbox (imerode, strel), which this MATLAB does not have: only (S) and (P) are shown.';
end
panels(end+1) = fcn_INTERNAL_panel(sameLines, ...
	2*Nshapes, secondsPerPanel+3.5, @(demoAxes, stepIndex) fcn_INTERNAL_drawSame(demoAxes, shapes(ceil(stepIndex/2)), originalGray, 0==mod(stepIndex,2)));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'2. No pre-computing: for the shape at one cut, (S) must first find the skeleton and store it (each stretch''s loops chained';
	'once), then read the shape at the cut; (P) polybuffer goes straight to the shape. The time for one cut, log scale.'}, ...
	1, secondsPerPanel+3.5, @(demoAxes, stepIndex) fcn_INTERNAL_drawNoPrecompute(demoAxes, shapes));
panels(end+1) = fcn_INTERNAL_panel({}, ...
	1+Nshapes, secondsPerPanel+4, @(demoAxes, stepIndex) fcn_INTERNAL_drawPrecomputed(demoAxes, shapes, stepIndex));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'4. The cut where the shape first splits in two. (S) the skeleton lists every event with its exact cut: it is read off the list.';
	sprintf('(P) polybuffer only answers "what is the shape at cut c?": it tries %.0f evenly spaced cuts until the shape has two regions,', NscanCuts);
	sprintf('then halves the gap until the cut is known to %.0e m. A split that lasts less than one try''s step could be missed.', splitTolerance)}, ...
	2*Nshapes, secondsPerPanel+1.5, @(demoAxes, stepIndex) fcn_INTERNAL_drawSplit(demoAxes, shapes(ceil(stepIndex/2)), originalGray, 2==mod(stepIndex-1,2)+1));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Summary, from this run: the four answers in pictures. Top: the same shape? and the first split. Bottom: the total time over';
	'many cuts (collision checks against a mapped obstacle), with the skeleton found here first, and with it handed over beforehand.'}, ...
	1, secondsPerPanel+7, @(demoAxes, stepIndex) fcn_INTERNAL_drawSummary(demoAxes, shapes, originalGray));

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

%% fcn_INTERNAL_measureShape
function oneShape = fcn_INTERNAL_measureShape(shapeName, shapeLabel, compareCut, pixelSize, NtimingCuts, NscanCuts, splitTolerance, flagHasImageToolbox)
% Everything the panels show for one shape, measured on this run. Short
% times are medians: each call timed alone, after an untimed first call
% (which also loads the functions).
oneShape = struct();
oneShape.Label = shapeLabel;
oneShape.Loops = fcn_VSkel_loadTestShape(shapeName);
if ~iscell(oneShape.Loops)
	oneShape.Loops = {oneShape.Loops};
end
oneShape.Outline = polyshape(oneShape.Loops{1}(1:end-1,:));
allPoints = vertcat(oneShape.Loops{:});
oneShape.Margin = 0.1*max(max(allPoints,[],1) - min(allPoints,[],1));
oneShape.CompareCut = compareCut;

% (S) the skeleton, found once: the median of 3
fcn_VSkel_polytopeFindVertexSkeleton(oneShape.Loops, FigNum=-1);
skeletonTimes = zeros(1,3);
for ith_repeat = 1:3
	skeletonTimer = tic;
	[oneShape.Cuts, oneShape.Skeleton] = fcn_VSkel_polytopeFindVertexSkeleton(oneShape.Loops, FigNum=-1);
	skeletonTimes(ith_repeat) = toc(skeletonTimer);
end
oneShape.SkeletonSeconds = median(skeletonTimes);

% (S) stored: each stretch's loops chained once (the median of 3), and
% how much memory the stored form takes against the skeleton's structure
fcn_INTERNAL_storeSkeleton(oneShape.Cuts, oneShape.Skeleton);
storeTimes = zeros(1,3);
for ith_repeat = 1:3
	storeTimer = tic;
	storedSkeleton = fcn_INTERNAL_storeSkeleton(oneShape.Cuts, oneShape.Skeleton);
	storeTimes(ith_repeat) = toc(storeTimer);
end
oneShape.Stored = storedSkeleton;
oneShape.StoreSeconds = median(storeTimes);
skeletonStructure = oneShape.Skeleton; %#ok<NASGU> whos reads it by name
storedInfo = whos('storedSkeleton');
structureInfo = whos('skeletonStructure');
oneShape.StoredBytes = storedInfo.bytes;
oneShape.StructureBytes = structureInfo.bytes;

% Per cut, at NtimingCuts cuts from 1% to 99% of the last event: (S) read
% from the stored skeleton, and (P)
timingCuts = linspace(0.01, 0.99, NtimingCuts)*oneShape.Cuts(end);
fcn_INTERNAL_outlineAtCut(oneShape.Stored, timingCuts(2)); % warm-ups: not timed
polybuffer(oneShape.Outline, -timingCuts(2), 'JointType', 'miter', 'MiterLimit', 1000);
storedTimes = zeros(1,NtimingCuts);
bufferTimes = zeros(1,NtimingCuts);
for ith_cut = 1:NtimingCuts
	cutTimer = tic;
	fcn_INTERNAL_outlineAtCut(oneShape.Stored, timingCuts(ith_cut));
	storedTimes(ith_cut) = toc(cutTimer);
	cutTimer = tic;
	polybuffer(oneShape.Outline, -timingCuts(ith_cut), 'JointType', 'miter', 'MiterLimit', 1000);
	bufferTimes(ith_cut) = toc(cutTimer);
end
oneShape.StoredSeconds = median(storedTimes);
oneShape.BufferSeconds = median(bufferTimes);
% With no pre-computing, (S) pays for everything at the one cut asked for
oneShape.OnceSeconds = oneShape.SkeletonSeconds + oneShape.StoreSeconds;

% Question 1: the areas at the compared cut. The rounded offset
% (polybuffer with round corners) is the shape an eroded image tends to
% as its pixels shrink.
comparePieces = fcn_INTERNAL_shapeAtCut(oneShape.Cuts, oneShape.Skeleton, compareCut);
oneShape.SkeletonArea = fcn_INTERNAL_outlineArea(fcn_INTERNAL_outlineAtCut(oneShape.Stored, compareCut));
oneShape.BufferShape = polybuffer(oneShape.Outline, -compareCut, 'JointType', 'miter', 'MiterLimit', 1000);
oneShape.BufferArea = area(oneShape.BufferShape);
oneShape.RoundArea = area(polybuffer(oneShape.Outline, -compareCut, 'JointType', 'round'));

% (E) the image: drawn into pixels with polyshape's isinterior (no toolbox
% needed), eroded with a disk of the cut's radius (median of 3), and
% compared pixel by pixel with the skeleton's shape drawn into the same
% pixels
oneShape.Image = struct('XLimits', [], 'YLimits', [], 'Differs', [], 'Area', NaN, 'ErrorPercent', NaN, 'ErodeSeconds', NaN, ...
	'ZoomCenter', [], 'ZoomHalfWidth', NaN);
if flagHasImageToolbox
	[insideImage, xCenters, yCenters] = fcn_INTERNAL_rasterize(oneShape.Outline, pixelSize, oneShape.Margin);
	diskShape = strel('disk', round(compareCut/pixelSize), 0);
	erodeTimes = zeros(1,3);
	for ith_repeat = 1:3
		erodeTimer = tic;
		erodedImage = imerode(insideImage, diskShape);
		erodeTimes(ith_repeat) = toc(erodeTimer);
	end
	[xGrid, yGrid] = meshgrid(xCenters, yCenters);
	skeletonImage = fcn_INTERNAL_insidePieces(comparePieces, xGrid, yGrid);
	oneShape.Image.XLimits = xCenters([1 end]);
	oneShape.Image.YLimits = yCenters([1 end]);
	oneShape.Image.Differs = xor(erodedImage, skeletonImage);
	oneShape.Image.Area = sum(erodedImage(:))*pixelSize^2;
	oneShape.Image.ErrorPercent = 100*(oneShape.Image.Area - oneShape.SkeletonArea)/oneShape.SkeletonArea;
	oneShape.Image.ErodeSeconds = median(erodeTimes);
	% Where to zoom in: the square window, a third of the shape's size,
	% that holds the most differing pixels (a box sum, done as two
	% one-dimensional sums)
	windowPixels = round(0.35*max(max(allPoints,[],1) - min(allPoints,[],1))/pixelSize);
	differCounts = conv2(ones(windowPixels,1), ones(1,windowPixels), double(oneShape.Image.Differs), 'same');
	[~, bestIndex] = max(differCounts(:));
	[bestRow, bestColumn] = ind2sub(size(differCounts), bestIndex);
	oneShape.Image.ZoomCenter = [xCenters(bestColumn) yCenters(bestRow)];
	oneShape.Image.ZoomHalfWidth = windowPixels*pixelSize/2;
end

% Question 4: the first split. (S) reads it from its events (median of 21
% readings); (P) searches over the cut (median of 3 searches)
[oneShape.SplitCut, oneShape.SolidCounts] = fcn_INTERNAL_firstSplit(oneShape.Cuts, oneShape.Skeleton);
lookupTimes = zeros(1,21);
for ith_repeat = 1:21
	lookupTimer = tic;
	fcn_INTERNAL_firstSplit(oneShape.Cuts, oneShape.Skeleton);
	lookupTimes(ith_repeat) = toc(lookupTimer);
end
oneShape.SplitLookupSeconds = median(lookupTimes);
searchTimes = zeros(1,3);
for ith_repeat = 1:3
	searchTimer = tic;
	[oneShape.BufferSplitCut, oneShape.ProbeCuts, oneShape.ProbeRegions] = ...
		fcn_INTERNAL_bufferSplitSearch(oneShape.Outline, oneShape.Cuts(end), NscanCuts, splitTolerance);
	searchTimes(ith_repeat) = toc(searchTimer);
end
oneShape.SplitSearchSeconds = median(searchTimes);
end % Ends fcn_INTERNAL_measureShape

%% fcn_INTERNAL_shapeAtCut
function pieces = fcn_INTERNAL_shapeAtCut(cut_distance, vertexSkeleton, thisCut)
% The shape at the cut thisCut, piece by piece, for drawing (not timed):
% the pieces of the last depth that starts at or before thisCut, each
% corner moved along its path by the rest of the way, and its edges
% chained into closed loops. Each piece comes back as its moved corners
% and its loops (empty for a finished point), so a drawing can show
% points and line segments their own way.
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

%% fcn_INTERNAL_storeSkeleton
function storedSkeleton = fcn_INTERNAL_storeSkeleton(cut_distance, vertexSkeleton)
% The skeleton in the form a robot would be handed with its map: for each
% stretch of cut between two events (each depth), every loop of every
% piece chained once, as one list of points with a NaN row between loops
% (Base), and beside each point its direction of travel for a cut of 1
% (Direction, zeros beside the NaN rows). Which corners join which does
% not change within a stretch, so the shape at any cut c in it is
% Base + Direction*(c - the stretch's first cut): one multiply-add. A
% finished point (a piece with no edges) has no outline and is left out.
Ndepths = numel(cut_distance);
storedSkeleton.Cuts = cut_distance;
storedSkeleton.Base = cell(1, Ndepths);
storedSkeleton.Direction = cell(1, Ndepths);
for ith_depth = 1:Ndepths
	basePoints = zeros(0,2);
	directions = zeros(0,2);
	depthPieces = vertexSkeleton(ith_depth).polytope;
	for ith_piece = 1:numel(depthPieces)
		thisPiece = depthPieces(ith_piece);
		if isempty(thisPiece.Faces)
			continue
		end
		% Chain the edges into loops by corner number: the loop function
		% walks the edges only, so corner numbers stand in for the corners
		Ncorners = size(thisPiece.Vertices,1);
		numberLoops = fcn_VSkel_polytopeLoopsFromFaces([(1:Ncorners)' (1:Ncorners)'], thisPiece.Faces, FigNum=-1);
		for ith_loop = 1:numel(numberLoops)
			cornerNumbers = numberLoops{ith_loop}(:,1);
			basePoints = [basePoints; thisPiece.Vertices(cornerNumbers,:); NaN NaN]; %#ok<AGROW>
			directions = [directions; thisPiece.vector_direction_of_unit_cut(cornerNumbers,:); 0 0]; %#ok<AGROW>
		end
	end
	storedSkeleton.Base{ith_depth} = basePoints;
	storedSkeleton.Direction{ith_depth} = directions;
end
end % Ends fcn_INTERNAL_storeSkeleton

%% fcn_INTERNAL_outlineAtCut
function outlinePoints = fcn_INTERNAL_outlineAtCut(storedSkeleton, thisCut)
% The shape at the cut thisCut, read from the stored skeleton: find the
% stretch the cut is in, then one multiply-add. The result is closed
% loops with a NaN row between them, as MATLAB's plot and fill take them.
thisDepth = find(storedSkeleton.Cuts <= thisCut + 1E-12, 1, 'last');
outlinePoints = storedSkeleton.Base{thisDepth} + storedSkeleton.Direction{thisDepth}*(thisCut - storedSkeleton.Cuts(thisDepth));
end % Ends fcn_INTERNAL_outlineAtCut

%% fcn_INTERNAL_outlineArea
function totalArea = fcn_INTERNAL_outlineArea(outlinePoints)
% The area inside the loops of an outline (NaN rows between loops): the
% signed areas of all its loops (outer loops counter-clockwise count
% plus, holes clockwise count minus)
totalArea = 0;
loopBreaks = [0; find(isnan(outlinePoints(:,1))); size(outlinePoints,1)+1];
for ith_loop = 1:numel(loopBreaks)-1
	thisLoop = outlinePoints(loopBreaks(ith_loop)+1:loopBreaks(ith_loop+1)-1, :);
	if size(thisLoop,1) >= 3
		totalArea = totalArea + fcn_INTERNAL_signedArea(thisLoop);
	end
end
end % Ends fcn_INTERNAL_outlineArea

%% fcn_INTERNAL_signedArea
function loopArea = fcn_INTERNAL_signedArea(thisLoop)
% A closed loop's area (shoelace formula): plus when counter-clockwise,
% minus when clockwise
loopArea = 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
end % Ends fcn_INTERNAL_signedArea

%% fcn_INTERNAL_rasterize
function [insideImage, xCenters, yCenters] = fcn_INTERNAL_rasterize(outline, pixelSize, margin)
% The shape drawn into pixels: true where a pixel's center is inside.
% A margin all round keeps the shape off the image's edge.
[xLimits, yLimits] = boundingbox(outline);
xCenters = xLimits(1)-margin:pixelSize:xLimits(2)+margin;
yCenters = yLimits(1)-margin:pixelSize:yLimits(2)+margin;
[xGrid, yGrid] = meshgrid(xCenters, yCenters);
insideImage = reshape(isinterior(outline, xGrid(:), yGrid(:)), size(xGrid));
end % Ends fcn_INTERNAL_rasterize

%% fcn_INTERNAL_insidePieces
function insideImage = fcn_INTERNAL_insidePieces(pieces, xGrid, yGrid)
% The skeleton's shape at a cut drawn into the image's pixels: a pixel is
% inside when its center is inside more outer loops than holes. A line
% segment (two corners and back) has no area and is skipped.
insideCount = zeros(size(xGrid));
for ith_piece = 1:numel(pieces)
	for ith_loop = 1:numel(pieces(ith_piece).Loops)
		thisLoop = pieces(ith_piece).Loops{ith_loop};
		if size(thisLoop,1) <= 3
			continue
		end
		insideCount = insideCount + sign(fcn_INTERNAL_signedArea(thisLoop))*inpolygon(xGrid, yGrid, thisLoop(:,1), thisLoop(:,2));
	end
end
insideImage = insideCount > 0;
end % Ends fcn_INTERNAL_insidePieces

%% fcn_INTERNAL_firstSplit
function [splitCut, solidCounts] = fcn_INTERNAL_firstSplit(cut_distance, vertexSkeleton)
% (S)'s way to find the first split: count the pieces with area (3 or
% more corners) at each depth of the skeleton; the first depth with more
% of them than at the start is the split, at that depth's exact cut. NaN
% if the shape never splits.
Ndepths = numel(cut_distance);
solidCounts = zeros(1, Ndepths);
for ith_depth = 1:Ndepths
	depthPieces = vertexSkeleton(ith_depth).polytope;
	for ith_piece = 1:numel(depthPieces)
		solidCounts(ith_depth) = solidCounts(ith_depth) + (size(depthPieces(ith_piece).Vertices,1) >= 3);
	end
end
splitDepth = find(solidCounts > solidCounts(1), 1, 'first');
if isempty(splitDepth)
	splitCut = NaN;
else
	splitCut = cut_distance(splitDepth);
end
end % Ends fcn_INTERNAL_firstSplit

%% fcn_INTERNAL_bufferSplitSearch
function [splitCut, probeCuts, probeRegions] = fcn_INTERNAL_bufferSplitSearch(outline, lastCut, NscanCuts, splitTolerance)
% (P)'s way to find the first split: polybuffer only answers "what is the
% shape at cut c?", so it tries cuts. First NscanCuts evenly spaced cuts
% up to lastCut (here the skeleton's last event; polybuffer alone would
% need some upper limit), until the shape has more than one region; then
% halving the gap between the last two tries until it is under
% splitTolerance. Every try is kept (probeCuts, probeRegions) for the
% picture. NaN if no split was found.
scanCuts = linspace(0, lastCut, NscanCuts+1);
probeCuts = zeros(1,0);
probeRegions = zeros(1,0);
splitCut = NaN;
for ith_scan = 2:numel(scanCuts)
	Nregions = polybuffer(outline, -scanCuts(ith_scan), 'JointType', 'miter', 'MiterLimit', 1000).NumRegions;
	probeCuts(end+1) = scanCuts(ith_scan); %#ok<AGROW>
	probeRegions(end+1) = Nregions; %#ok<AGROW>
	if Nregions > 1
		lowCut = scanCuts(ith_scan-1);
		highCut = scanCuts(ith_scan);
		while highCut - lowCut > splitTolerance
			middleCut = (lowCut + highCut)/2;
			Nregions = polybuffer(outline, -middleCut, 'JointType', 'miter', 'MiterLimit', 1000).NumRegions;
			probeCuts(end+1) = middleCut; %#ok<AGROW>
			probeRegions(end+1) = Nregions; %#ok<AGROW>
			if Nregions > 1
				highCut = middleCut;
			else
				lowCut = middleCut;
			end
		end
		splitCut = highCut;
		return
	end
end
end % Ends fcn_INTERNAL_bufferSplitSearch

%% fcn_INTERNAL_breakEven
function breakEven = fcn_INTERNAL_breakEven(onceSkeleton, perCutSkeleton, onceOther, perCutOther)
% The number of cuts after which the skeleton's total time (once plus per
% cut) is less than another way's: 1 if it is less from the first cut,
% Inf if it never is
if onceSkeleton + perCutSkeleton <= onceOther + perCutOther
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
if isinf(breakEven)
	crossText = 'never on this run (P is cheaper per cut)';
elseif breakEven <= 1
	crossText = 'from the first cut';
elseif breakEven < 10
	crossText = sprintf('from cut %.0f on', ceil(breakEven));
else
	crossText = sprintf('after about %s cuts', fcn_INTERNAL_roundText(breakEven));
end
end % Ends fcn_INTERNAL_crossText

%% fcn_INTERNAL_fasterText
function fasterText = fcn_INTERNAL_fasterText(skeletonSeconds, bufferSeconds)
% Which of (S) and (P) is faster, and by how many times, as text
if skeletonSeconds <= bufferSeconds
	fasterText = sprintf('(S) %s times faster', fcn_INTERNAL_ratioText(bufferSeconds/skeletonSeconds));
else
	fasterText = sprintf('(P) %s times faster', fcn_INTERNAL_ratioText(skeletonSeconds/bufferSeconds));
end
end % Ends fcn_INTERNAL_fasterText

%% fcn_INTERNAL_ratioText
function ratioText = fcn_INTERNAL_ratioText(ratio)
% A ratio as text: one decimal below 10, else rounded to 2 figures
if ratio < 10
	ratioText = sprintf('%.1f', ratio);
else
	ratioText = fcn_INTERNAL_roundText(ratio);
end
end % Ends fcn_INTERNAL_ratioText

%% fcn_INTERNAL_resetAxes
function fcn_INTERNAL_resetAxes(demoAxes)
% Every panel draws on the same axes, and some settings outlast a redraw
% (log scales, equal metres, hidden axes, tick labels): put them all back
axis(demoAxes, 'on');
axis(demoAxes, 'normal');
set(demoAxes, 'XScale', 'linear', 'YScale', 'linear', 'YDir', 'normal', 'XLimMode', 'auto', 'YLimMode', 'auto', ...
	'XTickMode', 'auto', 'YTickMode', 'auto', 'XTickLabelMode', 'auto', 'YTickLabelMode', 'auto');
grid(demoAxes, 'off');
xlabel(demoAxes, '');
ylabel(demoAxes, '');
end % Ends fcn_INTERNAL_resetAxes

%% fcn_INTERNAL_drawGoal
function stepLines = fcn_INTERNAL_drawGoal(demoAxes, oneShape, originalGray)
% One of the two shapes, with its skeleton, and what finding it took
fcn_INTERNAL_resetAxes(demoAxes);
fcn_INTERNAL_drawOriginal(demoAxes, oneShape, originalGray);
fcn_INTERNAL_mapAxes(demoAxes, oneShape);
legend(demoAxes, 'Location', 'southoutside', 'NumColumns', 3);
stepLines = {sprintf('%s: %.0f corners, %.0f events; its skeleton (orange) took %s to find.', oneShape.Label, ...
	size(oneShape.Loops{1},1)-1, numel(oneShape.Cuts)-1, fcn_INTERNAL_timeText(oneShape.SkeletonSeconds))};
end % Ends fcn_INTERNAL_drawGoal

%% fcn_INTERNAL_drawSame
function stepLines = fcn_INTERNAL_drawSame(demoAxes, oneShape, originalGray, flagZoom)
% Question 1 on one shape: the skeleton's shape at the compared cut (thin
% edges), polybuffer's shape dashed red, and on top the pixels where the
% eroded image differs from the skeleton's shape (magenta). With flagZoom,
% zoomed in where the image differs most. Every area named in the
% narration; the zoomed step splits the image's error into its two causes.
fcn_INTERNAL_resetAxes(demoAxes);
fill(demoAxes, oneShape.Loops{1}(:,1), oneShape.Loops{1}(:,2), originalGray, 'EdgeColor', 'none', 'DisplayName', 'Original shape');
plot(demoAxes, oneShape.Loops{1}(:,1), oneShape.Loops{1}(:,2), '-', 'Color', [0 0 0], 'LineWidth', 2, 'DisplayName', 'Walls');
fcn_INTERNAL_drawShrunk(demoAxes, oneShape, oneShape.CompareCut, true, 1.5);
fcn_INTERNAL_drawBuffer(demoAxes, oneShape.BufferShape);
flagHasImage = ~isempty(oneShape.Image.Differs);
if flagHasImage
	differColor = [0.85 0.1 0.6];
	pixelColors = repmat(reshape(differColor, 1, 1, 3), size(oneShape.Image.Differs,1), size(oneShape.Image.Differs,2));
	image(demoAxes, 'XData', oneShape.Image.XLimits, 'YData', oneShape.Image.YLimits, 'CData', pixelColors, ...
		'AlphaData', double(oneShape.Image.Differs), 'HandleVisibility', 'off');
	plot(demoAxes, NaN, NaN, 's', 'MarkerSize', 10, 'MarkerFaceColor', differColor, 'MarkerEdgeColor', 'none', ...
		'DisplayName', '(E) the image differs from (S) here');
end
fcn_INTERNAL_mapAxes(demoAxes, oneShape);
legend(demoAxes, 'Location', 'southoutside', 'NumColumns', 2);
if flagZoom && flagHasImage
	zoomCenter = oneShape.Image.ZoomCenter;
	zoomHalf = oneShape.Image.ZoomHalfWidth;
	axis(demoAxes, [zoomCenter(1)+zoomHalf*[-1 1] zoomCenter(2)+zoomHalf*[-1 1]]);
	roundPercent = 100*(oneShape.RoundArea - oneShape.SkeletonArea)/oneShape.SkeletonArea;
	stepLines = {sprintf('%s, zoomed in where (E) differs most. Of (E)''s %+.1f%%: %+.1f%% is the rounded corners (the rounded offset, %.4f m^2),', ...
		oneShape.Label, oneShape.Image.ErrorPercent, roundPercent, oneShape.RoundArea);
		sprintf('%+.1f%% the pixels'' steps. One erosion took %s, %s times polybuffer''s %s.', oneShape.Image.ErrorPercent - roundPercent, ...
		fcn_INTERNAL_timeText(oneShape.Image.ErodeSeconds), fcn_INTERNAL_roundText(oneShape.Image.ErodeSeconds/oneShape.BufferSeconds), ...
		fcn_INTERNAL_timeText(oneShape.BufferSeconds))};
	return
end
stepLines = {sprintf('%s at a cut of %.1f m: areas (S) %.6f m^2 and (P) %.6f m^2, apart by %.0e m^2.', oneShape.Label, ...
	oneShape.CompareCut, oneShape.SkeletonArea, oneShape.BufferArea, abs(oneShape.SkeletonArea - oneShape.BufferArea))};
if flagHasImage
	stepLines{end+1} = sprintf('(E) %.4f m^2, %+.1f%% from (S).', oneShape.Image.Area, oneShape.Image.ErrorPercent);
end
end % Ends fcn_INTERNAL_drawSame

%% fcn_INTERNAL_drawBars
function fcn_INTERNAL_drawBars(demoAxes, shapes, barSeconds, barNames, barColors)
% Grouped bars, one group per shape, log scale, each bar labeled with its
% time; barSeconds has one row per shape and one column per way
fcn_INTERNAL_resetAxes(demoAxes);
lowLimit = 10^floor(log10(min(barSeconds(:))));
highLimit = 10^ceil(log10(max(barSeconds(:)))+0.5);
barHandles = bar(demoAxes, barSeconds, 'grouped', 'BaseValue', lowLimit);
for ith_bar = 1:numel(barHandles)
	set(barHandles(ith_bar), 'FaceColor', barColors(ith_bar,:), 'EdgeColor', 'none', 'DisplayName', barNames{ith_bar});
	for ith_shape = 1:size(barSeconds,1)
		text(demoAxes, barHandles(ith_bar).XEndPoints(ith_shape), barSeconds(ith_shape,ith_bar), ...
			fcn_INTERNAL_timeText(barSeconds(ith_shape,ith_bar)), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 11);
	end
end
set(demoAxes, 'YScale', 'log', 'YLim', [lowLimit highLimit], 'XTick', 1:numel(shapes), 'XTickLabel', {shapes.Label});
grid(demoAxes, 'on');
ylabel(demoAxes, 'Time (s), log scale');
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'vertical');
end % Ends fcn_INTERNAL_drawBars

%% fcn_INTERNAL_drawNoPrecompute
function stepLines = fcn_INTERNAL_drawNoPrecompute(demoAxes, shapes)
% Question 2: one cut, with nothing found beforehand
skeletonTotal = [shapes.OnceSeconds]' + [shapes.StoredSeconds]';
fcn_INTERNAL_drawBars(demoAxes, shapes, [skeletonTotal [shapes.BufferSeconds]'], ...
	{'(S) find the skeleton, store it, then read the shape at the cut', '(P) polybuffer at the cut'}, [0 0.25 0.6; 0.85 0 0]);
stepLines = cell(1, numel(shapes));
for ith_shape = 1:numel(shapes)
	stepLines{ith_shape} = sprintf('%s: %s.', shapes(ith_shape).Label, fcn_INTERNAL_fasterText(skeletonTotal(ith_shape), shapes(ith_shape).BufferSeconds));
end
stepLines = {[strjoin(stepLines, '  ') '  With no map made beforehand, polybuffer is the choice.']};
end % Ends fcn_INTERNAL_drawNoPrecompute

%% fcn_INTERNAL_drawPrecomputed
function stepLines = fcn_INTERNAL_drawPrecomputed(demoAxes, shapes, stepIndex)
% Question 3. Step 1: the time per cut, both shapes, as bars. Steps after
% it, one per shape: the total time over many cuts, with the skeleton
% handed over beforehand (a map given to the robot), and with it found
% here first, to show when finding it pays back. The narration names the
% shape first (Sean, T009b).
if 1==stepIndex
	fcn_INTERNAL_drawBars(demoAxes, shapes, [[shapes.StoredSeconds]' [shapes.BufferSeconds]'], ...
		{'(S) read the shape at the cut from the stored skeleton', '(P) polybuffer at the cut'}, [0 0.25 0.6; 0.85 0 0]);
	stepLines = {'3. Both shapes, skeleton found beforehand (a mapped site): the time per cut. (S) is stored with its map: for each stretch';
		'between two events, its loops chained once, so the shape at a cut is one multiply-add. (P) polybuffer starts from scratch at each cut.'};
	shapeTexts = cell(1, numel(shapes));
	for ith_shape = 1:numel(shapes)
		shapeTexts{ith_shape} = sprintf('%s: %s, stored in %s.', shapes(ith_shape).Label, ...
			fcn_INTERNAL_fasterText(shapes(ith_shape).StoredSeconds, shapes(ith_shape).BufferSeconds), fcn_INTERNAL_bytesText(shapes(ith_shape).StoredBytes));
	end
	stepLines{end+1} = strjoin(shapeTexts, '  ');
	return
end
oneShape = shapes(stepIndex-1);
fcn_INTERNAL_resetAxes(demoAxes);
breakEven = fcn_INTERNAL_drawTotals(demoAxes, oneShape, 2.5, 11);
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'vertical');
stepLines = {sprintf('3. %s, skeleton found beforehand: the total time over many cuts, such as collision checks against a mapped obstacle.', oneShape.Label);
	sprintf('Handed over with the map: %s at every cut. Found here first (%s, once), (S) pays for itself %s.', ...
	fcn_INTERNAL_fasterText(oneShape.StoredSeconds, oneShape.BufferSeconds), fcn_INTERNAL_timeText(oneShape.OnceSeconds), fcn_INTERNAL_crossText(breakEven))};
end % Ends fcn_INTERNAL_drawPrecomputed

%% fcn_INTERNAL_drawTotals
function breakEven = fcn_INTERNAL_drawTotals(demoAxes, oneShape, lineWidth, fontSize)
% The total time over 1 to a million cuts, log-log: (S) handed over with
% the map, (S) found here first then read, and (P); a circle where the
% second passes (P), with its number of cuts. Returns that number (Inf
% if never).
Ncuts = logspace(0, 6, 200);
totalGiven = Ncuts*oneShape.StoredSeconds;
totalFound = oneShape.OnceSeconds + Ncuts*oneShape.StoredSeconds;
totalBuffer = Ncuts*oneShape.BufferSeconds;
plot(demoAxes, Ncuts, totalGiven, '-', 'Color', [0 0.25 0.6], 'LineWidth', lineWidth, 'DisplayName', '(S) skeleton handed over with the map, read at each cut');
plot(demoAxes, Ncuts, totalFound, '-.', 'Color', [0.35 0.55 0.85], 'LineWidth', lineWidth, 'DisplayName', '(S) skeleton found here first, then read at each cut');
plot(demoAxes, Ncuts, totalBuffer, '--', 'Color', [0.85 0 0], 'LineWidth', lineWidth, 'DisplayName', '(P) polybuffer at each cut');
breakEven = fcn_INTERNAL_breakEven(oneShape.OnceSeconds, oneShape.StoredSeconds, 0, oneShape.BufferSeconds);
if isfinite(breakEven) && breakEven > 1 && breakEven <= Ncuts(end)
	pointTime = breakEven*oneShape.BufferSeconds;
	plot(demoAxes, breakEven, pointTime, 'o', 'MarkerSize', 2+4*lineWidth, 'LineWidth', 2, 'Color', [0 0 0], 'HandleVisibility', 'off');
	text(demoAxes, breakEven, pointTime, sprintf('  about %s cuts', fcn_INTERNAL_roundText(breakEven)), 'VerticalAlignment', 'top', 'FontSize', fontSize);
end
allTotals = [totalGiven totalFound totalBuffer];
set(demoAxes, 'XScale', 'log', 'YScale', 'log', 'XLim', Ncuts([1 end]), ...
	'YLim', [10^floor(log10(min(allTotals))) 10^ceil(log10(max(allTotals)))]);
grid(demoAxes, 'on');
xlabel(demoAxes, 'Number of cuts asked for');
ylabel(demoAxes, 'Total time (s)');
end % Ends fcn_INTERNAL_drawTotals

%% fcn_INTERNAL_drawSplit
function stepLines = fcn_INTERNAL_drawSplit(demoAxes, oneShape, originalGray, flagSearch)
% Question 4 on one shape. The map (flagSearch false): the shape at its
% first split, by (S), with polybuffer's at the same cut. The search
% (flagSearch true): the number of pieces against the cut, (S)'s split
% cut a blue line, and every cut polybuffer tried a red dot.
fcn_INTERNAL_resetAxes(demoAxes);
if isnan(oneShape.SplitCut)
	fcn_INTERNAL_drawOriginal(demoAxes, oneShape, originalGray);
	fcn_INTERNAL_mapAxes(demoAxes, oneShape);
	stepLines = {sprintf('%s: this shape never splits in two; it shrinks away as one piece.', oneShape.Label)};
	return
end
if ~flagSearch
	fcn_INTERNAL_drawOriginal(demoAxes, oneShape, originalGray);
	fcn_INTERNAL_drawShrunk(demoAxes, oneShape, oneShape.SplitCut, true);
	fcn_INTERNAL_drawBuffer(demoAxes, polybuffer(oneShape.Outline, -oneShape.SplitCut, 'JointType', 'miter', 'MiterLimit', 1000));
	fcn_INTERNAL_mapAxes(demoAxes, oneShape);
	legend(demoAxes, 'Location', 'southoutside', 'NumColumns', 3);
	stepLines = {sprintf('%s: the shape at its first split, a cut of %.6f m by (S); polybuffer''s search found %.6f m.', ...
		oneShape.Label, oneShape.SplitCut, oneShape.BufferSplitCut)};
	return
end
stairs(demoAxes, oneShape.Cuts, oneShape.SolidCounts, '-', 'Color', [0 0.25 0.6], 'LineWidth', 2.5, 'DisplayName', '(S) pieces with area, from the skeleton''s events');
plot(demoAxes, oneShape.SplitCut*[1 1], [0 max([oneShape.SolidCounts oneShape.ProbeRegions])+1], ':', 'Color', [0 0.25 0.6], 'LineWidth', 2, ...
	'DisplayName', sprintf('(S) first split, %.6f m', oneShape.SplitCut));
plot(demoAxes, oneShape.ProbeCuts, oneShape.ProbeRegions, 'o', 'MarkerSize', 5, 'MarkerFaceColor', [0.85 0 0], 'MarkerEdgeColor', 'none', ...
	'DisplayName', sprintf('(P) each cut polybuffer tried (%.0f)', numel(oneShape.ProbeCuts)));
set(demoAxes, 'XLim', [0 oneShape.Cuts(end)], 'YLim', [0 max([oneShape.SolidCounts oneShape.ProbeRegions])+1]);
grid(demoAxes, 'on');
xlabel(demoAxes, 'Cut (m)');
ylabel(demoAxes, 'Number of separate pieces');
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'vertical');
stepLines = {sprintf('%s: (S) read the split in %s; (P) %.0f polybuffer calls, %s, %s times longer.', oneShape.Label, ...
	fcn_INTERNAL_timeText(oneShape.SplitLookupSeconds), numel(oneShape.ProbeCuts), fcn_INTERNAL_timeText(oneShape.SplitSearchSeconds), ...
	fcn_INTERNAL_roundText(oneShape.SplitSearchSeconds/oneShape.SplitLookupSeconds))};
end % Ends fcn_INTERNAL_drawSplit

%% fcn_INTERNAL_drawSummary
function stepLines = fcn_INTERNAL_drawSummary(demoAxes, shapes, originalGray)
% The four answers as a picture in tiles (Sean, T009b), every title
% written from this run's numbers. Top row: (S) and (P) the same shape;
% (S) and (E) not; the first split, (S) read against (P) searched, as log
% bars with each shape at its split inset above. Bottom row, one tile
% per shape: the total time over many cuts, the skeleton handed over
% with the map or found here first, against (P). The main axes are
% hidden; the tiles are axes tagged 'demoPanels_tile', which the
% navigator deletes before the next step.
set(demoAxes, 'Visible', 'off');
demoFigure = ancestor(demoAxes, 'figure');
tileRegion = get(demoAxes, 'OuterPosition');
tileRegion(4) = tileRegion(4) + 0.04; % the narration is two lines: use the room under it
Nshapes = numel(shapes);
bushShape = shapes(end); % the most detailed shape, for the two map tiles
tileFont = 8;

% Top left: (S) and (P), the same shape
tileAxes = fcn_INTERNAL_makeTile(demoFigure, tileRegion, 1, 3, 1, tileFont);
fill(tileAxes, bushShape.Loops{1}(:,1), bushShape.Loops{1}(:,2), originalGray, 'EdgeColor', 'none');
plot(tileAxes, bushShape.Loops{1}(:,1), bushShape.Loops{1}(:,2), '-', 'Color', [0 0 0], 'LineWidth', 1);
fcn_INTERNAL_drawShrunk(tileAxes, bushShape, bushShape.CompareCut, false, 1.5);
[xValues, yValues] = boundary(bushShape.BufferShape);
plot(tileAxes, xValues, yValues, ':', 'Color', [0.85 0 0], 'LineWidth', 2);
fcn_INTERNAL_mapAxes(tileAxes, bushShape);
xlabel(tileAxes, '');
ylabel(tileAxes, '');
areaGaps = abs([shapes.SkeletonArea] - [shapes.BufferArea]);
title(tileAxes, {'Same shape, (S) and (P)? Yes'; sprintf('(S) blue, (P) red dots; areas within %.0e m^2', max(areaGaps))}, 'FontSize', tileFont);

% Top middle: (S) and (E), not the same shape
tileAxes = fcn_INTERNAL_makeTile(demoFigure, tileRegion, 1, 3, 2, tileFont);
fill(tileAxes, bushShape.Loops{1}(:,1), bushShape.Loops{1}(:,2), originalGray, 'EdgeColor', [0 0 0], 'LineWidth', 1);
fcn_INTERNAL_drawShrunk(tileAxes, bushShape, bushShape.CompareCut, false, 1.5);
if isempty(bushShape.Image.Differs)
	fcn_INTERNAL_mapAxes(tileAxes, bushShape);
	title(tileAxes, {'Same shape, (S) and (E)?'; 'not measured: no Image Processing Toolbox'}, 'FontSize', tileFont);
else
	differColor = [0.85 0.1 0.6];
	pixelColors = repmat(reshape(differColor, 1, 1, 3), size(bushShape.Image.Differs,1), size(bushShape.Image.Differs,2));
	image(tileAxes, 'XData', bushShape.Image.XLimits, 'YData', bushShape.Image.YLimits, 'CData', pixelColors, ...
		'AlphaData', double(bushShape.Image.Differs));
	fcn_INTERNAL_mapAxes(tileAxes, bushShape);
	zoomCenter = bushShape.Image.ZoomCenter;
	zoomHalf = bushShape.Image.ZoomHalfWidth;
	axis(tileAxes, [zoomCenter(1)+zoomHalf*[-1 1] zoomCenter(2)+zoomHalf*[-1 1]]);
	errorPercents = arrayfun(@(oneShape) oneShape.Image.ErrorPercent, shapes);
	title(tileAxes, {'Same shape, (S) and (E)? No: (E) dropped'; ...
		sprintf('magenta pixels off; area %+.1f%% to %+.1f%%', min(errorPercents), max(errorPercents))}, 'FontSize', tileFont);
end
xlabel(tileAxes, '');
ylabel(tileAxes, '');

% Top right: the first split, (S) read against (P) searched
tileAxes = fcn_INTERNAL_makeTile(demoFigure, tileRegion, 1, 3, 3, tileFont);
splitSeconds = [[shapes.SplitLookupSeconds]' [shapes.SplitSearchSeconds]'];
splitSeconds(isnan([shapes.SplitCut]), :) = NaN;
lowLimit = 10^floor(log10(min(splitSeconds(:))));
highLimit = 10^(log10(lowLimit) + (log10(max(splitSeconds(:))) - log10(lowLimit))/0.45); % bars fill the lower 45%
barHandles = bar(tileAxes, splitSeconds, 'grouped', 'BaseValue', lowLimit);
barColors = [0 0.25 0.6; 0.85 0 0];
for ith_bar = 1:2
	set(barHandles(ith_bar), 'FaceColor', barColors(ith_bar,:), 'EdgeColor', 'none');
	for ith_shape = 1:Nshapes
		if ~isnan(splitSeconds(ith_shape,ith_bar))
			text(tileAxes, barHandles(ith_bar).XEndPoints(ith_shape), splitSeconds(ith_shape,ith_bar), ...
				fcn_INTERNAL_timeText(splitSeconds(ith_shape,ith_bar)), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', tileFont-1);
		end
	end
end
set(tileAxes, 'YScale', 'log', 'YLim', [lowLimit highLimit], 'XLim', [0.5 Nshapes+0.5], 'XTick', 1:Nshapes, 'XTickLabel', {shapes.Label});
grid(tileAxes, 'on');
ylabel(tileAxes, 'Time (s)');
splitRatios = splitSeconds(:,2)./splitSeconds(:,1);
title(tileAxes, {'First split: (S) read, blue; (P) searched, red'; ...
	sprintf('(S) %s to %s times faster', fcn_INTERNAL_roundText(min(splitRatios)), fcn_INTERNAL_roundText(max(splitRatios)))}, 'FontSize', tileFont);
% Each shape at its first split, inset in the white space above its bars
barPosition = get(tileAxes, 'Position');
for ith_shape = 1:Nshapes
	oneShape = shapes(ith_shape);
	if isnan(oneShape.SplitCut)
		continue
	end
	slotWidth = barPosition(3)/Nshapes;
	insetAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', 'FontSize', tileFont-2, ...
		'Position', [barPosition(1)+(ith_shape-1)*slotWidth+0.1*slotWidth, barPosition(2)+0.6*barPosition(4), 0.8*slotWidth, 0.38*barPosition(4)]);
	hold(insetAxes, 'on');
	fill(insetAxes, oneShape.Loops{1}(:,1), oneShape.Loops{1}(:,2), originalGray, 'EdgeColor', [0 0 0], 'LineWidth', 0.5);
	fcn_INTERNAL_drawShrunk(insetAxes, oneShape, oneShape.SplitCut, false, 1);
	fcn_INTERNAL_mapAxes(insetAxes, oneShape);
	set(insetAxes, 'XTick', [], 'YTick', [], 'Box', 'on');
	xlabel(insetAxes, '');
	ylabel(insetAxes, '');
	grid(insetAxes, 'off');
end

% Bottom row: the total time over many cuts, one tile per shape
for ith_shape = 1:Nshapes
	oneShape = shapes(ith_shape);
	tileAxes = fcn_INTERNAL_makeTile(demoFigure, tileRegion, 2, Nshapes, ith_shape, tileFont);
	breakEven = fcn_INTERNAL_drawTotals(tileAxes, oneShape, 1.5, tileFont-1);
	if 1==ith_shape
		legend(tileAxes, {'(S) handed over with the map', '(S) found here first', '(P) polybuffer'}, 'Location', 'southeast', 'FontSize', tileFont-1);
	end
	title(tileAxes, {sprintf('%s. Handed over with the map: %s at every cut', oneShape.Label, ...
		fcn_INTERNAL_fasterText(oneShape.StoredSeconds, oneShape.BufferSeconds)); ...
		sprintf('Found here first: (S) passes (P) %s', fcn_INTERNAL_crossText(breakEven))}, 'FontSize', tileFont);
end
stepLines = {};
end % Ends fcn_INTERNAL_drawSummary

%% fcn_INTERNAL_makeTile
function tileAxes = fcn_INTERNAL_makeTile(demoFigure, tileRegion, rowIndex, Ncolumns, columnIndex, tileFont)
% One tile of the summary: axes in row rowIndex (1 top, 2 bottom) and
% column columnIndex of Ncolumns, inside tileRegion (the main axes' place,
% normalized), with room left for a two-line title and the tick labels;
% tagged 'demoPanels_tile' so the navigator deletes it before the next step
rowHeight = tileRegion(4)/2;
columnWidth = tileRegion(3)/Ncolumns;
tileLeft = tileRegion(1) + (columnIndex-1)*columnWidth;
tileBottom = tileRegion(2) + (2-rowIndex)*rowHeight;
tileAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', 'FontSize', tileFont, ...
	'Position', [tileLeft+0.06, tileBottom+0.055, columnWidth-0.075, rowHeight-0.055-0.075]);
hold(tileAxes, 'on');
end % Ends fcn_INTERNAL_makeTile

%% fcn_INTERNAL_bytesText
function bytesText = fcn_INTERNAL_bytesText(Nbytes)
% A memory size as text, in kB below a megabyte, else in MB
if Nbytes < 1024^2
	bytesText = sprintf('%.0f kB', Nbytes/1024);
else
	bytesText = sprintf('%.1f MB', Nbytes/1024^2);
end
end % Ends fcn_INTERNAL_bytesText

%% fcn_INTERNAL_drawOriginal
function fcn_INTERNAL_drawOriginal(demoAxes, oneShape, originalGray)
% The original shape: its area light gray, its skeleton orange (thin), its
% walls black
fill(demoAxes, oneShape.Loops{1}(:,1), oneShape.Loops{1}(:,2), originalGray, 'EdgeColor', 'none', 'DisplayName', 'Original shape');
skeletonHandle = fcn_INTERNAL_drawSkeleton(demoAxes, oneShape.Cuts, oneShape.Skeleton);
set(skeletonHandle, 'HandleVisibility', 'on', 'DisplayName', 'Vertex skeleton');
plot(demoAxes, oneShape.Loops{1}(:,1), oneShape.Loops{1}(:,2), '-', 'Color', [0 0 0], 'LineWidth', 2, 'DisplayName', 'Walls');
end % Ends fcn_INTERNAL_drawOriginal

%% fcn_INTERNAL_drawShrunk
function fcn_INTERNAL_drawShrunk(demoAxes, oneShape, thisCut, flagInLegend, edgeWidth)
% The shape at the cut thisCut, from the skeleton: pieces with area pale
% blue with dark blue edges (edgeWidth, 3 points unless given); a line
% segment is two edges pressed together, so twice as thick; a finished
% point a dark blue dot of that same width (Sean, D027)
if nargin < 5
	edgeWidth = 3;
end
collapsedWidth = 2*edgeWidth;
edgeColor = [0 0.25 0.6];
pieces = fcn_INTERNAL_shapeAtCut(oneShape.Cuts, oneShape.Skeleton, thisCut);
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
				set(fillHandle, 'HandleVisibility', 'on', 'DisplayName', sprintf('(S) skeleton''s shape at %.3g m', thisCut));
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
function fcn_INTERNAL_mapAxes(demoAxes, oneShape)
% Axes for a map: equal metres both ways, a grid, and a margin round the
% shape (a tenth of its size)
allPoints = vertcat(oneShape.Loops{:});
axis(demoAxes, 'equal');
axis(demoAxes, [min(allPoints(:,1))-oneShape.Margin max(allPoints(:,1))+oneShape.Margin ...
	min(allPoints(:,2))-oneShape.Margin max(allPoints(:,2))+oneShape.Margin]);
grid(demoAxes, 'on');
xlabel(demoAxes, 'x (m)');
ylabel(demoAxes, 'y (m)');
end % Ends fcn_INTERNAL_mapAxes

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
