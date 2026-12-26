% script_demo_VSkel_scaling.m
% Demo: how the time to find a vertex skeleton grows with the number of
% corners, for convex and for non-convex shapes: measured as the demo starts,
% on this computer, and compared with what the steps of the code predict.
%
% How to run: first run script_demo_VSkel from the repo root (it puts
% this repo's folders on the path), then either choose this demo from its
% menu, or type:
%       script_demo_VSkel_scaling
% To open it at a given panel (the explanation file names panels), set
% demoStartPanel first, for example:
%       demoStartPanel = 3; script_demo_VSkel_scaling
%
% It shows its work in one figure of panels, with buttons along the bottom
% to go back and forward, and to play slower or faster
% (fcn_VSkel_demoPanels). It plays by itself, then waits until the figure is
% closed; then it prints the calls behind it, to copy, in the Command
% Window. Times differ from computer to computer and from run to run: how
% they grow is what matters, not the numbers.
% Colours: convex shapes blue, non-convex shapes red, the prediction dark,
% growth laws that do not fit light gray.
% Explanation: Documents/Documentation_VSkel_DemoExplanation_scaling.md
%
% This script was written on 2026_12_26 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v1.0 (2026-12-06)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write: menu demo 11, how the time grows (VertexSkeleton W063, D085)

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerPanel = 7;                      % how long a still panel shows while playing
secondsPerStep = 2.5;                     % how long each step of a panel with steps shows
cornerCounts = [10 18 32 56 100 180 320 560]; % corners of the shapes timed, one convex and one non-convex shape of each
shownCounts = [1 3 4 5];                  % which of the convex ones the first panel shows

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
goalText = sprintf('%s: how a skeleton''s time grows with corners and convexity', demoLabel);

%% The shapes and their times
fprintf(1, 'Scaling demo: timing %d skeletons (about 10 s)...\n', 2*numel(cornerCounts));
timing = fcn_INTERNAL_timeAll(cornerCounts);

%% The panels
panels = struct('Lines', {}, 'Nsteps', {}, 'Seconds', {}, 'DrawFcn', {});
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 1: how does the time to find a vertex skeleton grow with the number of corners?';
	'And does it matter whether the shape is convex? Four convex shapes to start, timed now on this computer'}, ...
	numel(shownCounts), secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawFirst(demoAxes, timing, shownCounts(1:stepIndex)));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 2: what the code does predicts it. Left: each event removes about one corner, so there are about n events';
	'Middle: at each event a few corners are tested against all n walls. Right: n events x n work = corners squared'}, ...
	1, secondsPerPanel+3, @(demoAxes, stepIndex) fcn_INTERNAL_drawPrediction(demoAxes, timing));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Panel 3: %d random convex shapes against the prediction: a fixed cost per event, plus corners squared', numel(cornerCounts));
	fcn_INTERNAL_fitSentence(timing.Convex)}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawConvex(demoAxes, timing));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 4: the same corners, pushed in at random, give non-convex shapes. Do they take longer?';
	fcn_INTERNAL_ratioSentence(timing)}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawBoth(demoAxes, timing));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Summary: the time grows toward corners squared, not cubed and not exponentially';
	'Convex shapes are faster, and the more so the more corners they have'}, ...
	1, secondsPerPanel+3, @(demoAxes, stepIndex) fcn_INTERNAL_drawSummary(demoAxes, timing));

%% Show the panels
fcn_VSkel_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VSkel_scaling', StartPanel=startPanel);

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
colors.Convex    = [0.10 0.42 0.85];
colors.NonConvex = [0.85 0.15 0.15];
colors.Predicted = 0.15*[1 1 1];
colors.Other     = 0.70*[1 1 1];
colors.Floor     = 0.94*[1 1 1];
colors.Outline   = 0.25*[1 1 1];
end % Ends fcn_INTERNAL_colors

%% fcn_INTERNAL_timeAll
function timing = fcn_INTERNAL_timeAll(cornerCounts)
% One convex and one non-convex shape for each number of corners: the shape,
% its skeleton as lines, how many events it has, and its time (the shortest
% of a few runs, which other programs disturb least)
timing.Ncorners = cornerCounts;
randomStream = RandStream('mt19937ar', 'Seed', 11);
kindNames = {'Convex','NonConvex'};
fcn_VSkel_polytopeFindVertexSkeleton([0 0; 2 0; 2 1; 1 0.5; 0 1; 0 0], FigNum=-1); % the first call loads the code
for ith_size = 1:numel(cornerCounts)
	Ncorners = cornerCounts(ith_size);
	angles = 2*pi*((1:Ncorners)' + 0.6*rand(randomStream,Ncorners,1))/Ncorners;
	stretch = 0.6 + 0.4*rand(randomStream);
	convexPoints = [10*cos(angles) 10*stretch*sin(angles)]; % on an ellipse: convex
	pushedPoints = (1 - 0.3*rand(randomStream,Ncorners,1)).*convexPoints;
	shapes = {convexPoints([1:end 1],:), pushedPoints([1:end 1],:)};
	for ith_kind = 1:2
		Nruns = 2 + 3*(Ncorners<=100);
		seconds = zeros(1,Nruns);
		for ith_run = 1:Nruns
			startTime = tic;
			[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(shapes{ith_kind}, FigNum=-1);
			seconds(ith_run) = toc(startTime);
		end
		timing.(kindNames{ith_kind}).Shape{ith_size} = shapes{ith_kind};
		timing.(kindNames{ith_kind}).Lines{ith_size} = fcn_INTERNAL_skeletonLines(cut_distance, vertexSkeleton);
		timing.(kindNames{ith_kind}).Seconds(ith_size) = min(seconds);
		timing.(kindNames{ith_kind}).Nevents(ith_size) = numel(cut_distance) - 1;
	end
end
for ith_kind = 1:2
	timing.(kindNames{ith_kind}).Ncorners = cornerCounts;
	timing.(kindNames{ith_kind}).Fit = fcn_INTERNAL_fit(cornerCounts, timing.(kindNames{ith_kind}).Seconds);
end
end % Ends fcn_INTERNAL_timeAll

%% fcn_INTERNAL_skeletonLines
function lineRows = fcn_INTERNAL_skeletonLines(cut_distance, vertexSkeleton)
% The skeleton's paths, [x1 y1 x2 y2] per row
lineRows = cell(numel(cut_distance)-1,1);
for ith_depth = 1:numel(cut_distance)-1
	for thisPolytope = vertexSkeleton(ith_depth).polytope(:)'
		moves = thisPolytope.vector_direction_of_unit_cut*(cut_distance(ith_depth+1) - cut_distance(ith_depth));
		lineRows{ith_depth} = [lineRows{ith_depth}; thisPolytope.Vertices thisPolytope.Vertices+moves];
	end
end
lineRows = vertcat(lineRows{:});
end % Ends fcn_INTERNAL_skeletonLines

%% fcn_INTERNAL_fit
function fit = fcn_INTERNAL_fit(Ncorners, seconds)
% The prediction: time = a*corners + b*corners^2, with a and b from the
% times themselves, every shape counting alike (relative errors)
weights = 1./seconds(:);
coefficients = lsqnonneg([Ncorners(:) Ncorners(:).^2].*weights, ones(numel(seconds),1));
fit.TimeOf = @(n) coefficients(1)*n + coefficients(2)*n.^2;
fit.LargestError = max(abs(fit.TimeOf(Ncorners)./seconds - 1));
end % Ends fcn_INTERNAL_fit

%% fcn_INTERNAL_fitSentence
function sentence = fcn_INTERNAL_fitSentence(kind)
% What panel 3 says about the fit, from this run
sentence = sprintf('The largest shape has %.0f times the corners of the smallest, and took %.0f times as long. Largest miss: %.0f%%', ...
	kind.Ncorners(end)/kind.Ncorners(1), kind.Seconds(end)/kind.Seconds(1), 100*kind.Fit.LargestError);
end % Ends fcn_INTERNAL_fitSentence

%% fcn_INTERNAL_ratioSentence
function sentence = fcn_INTERNAL_ratioSentence(timing)
% What panel 4 says about the two kinds, from this run
ratios = timing.NonConvex.Seconds./timing.Convex.Seconds;
sentence = sprintf('With %d corners the non-convex one took %.1f times the convex time; with %d corners, %.1f times', ...
	timing.Ncorners(1), ratios(1), timing.Ncorners(end), ratios(end));
end % Ends fcn_INTERNAL_ratioSentence

%% fcn_INTERNAL_drawShape
function fcn_INTERNAL_drawShape(tileAxes, loop, lineRows, lineColor)
% A shape light gray with its skeleton in colour
colors = fcn_INTERNAL_colors();
fill(tileAxes, loop(:,1), loop(:,2), colors.Floor, 'EdgeColor', colors.Outline, 'LineWidth', 1.5);
gaps = nan(size(lineRows,1),1);
xValues = [lineRows(:,[1 3]) gaps]';
yValues = [lineRows(:,[2 4]) gaps]';
plot(tileAxes, xValues(:), yValues(:), '-', 'Color', lineColor, 'LineWidth', 0.75);
fcn_INTERNAL_tileView(tileAxes, [-10.5 10.5 -10.5 10.5]);
set(tileAxes, 'Visible', 'off');
end % Ends fcn_INTERNAL_drawShape

%% fcn_INTERNAL_drawFirst
function stepLines = fcn_INTERNAL_drawFirst(demoAxes, timing, shownNow)
% The first shapes in a row over the axes of their times
colors = fcn_INTERNAL_colors();
[demoFigure, ~, areaBox] = fcn_INTERNAL_slots(demoAxes, 0);
tileWidth = areaBox(3)/4;
topHeight = 0.42*areaBox(4);
for ith_shown = 1:numel(shownNow)
	tileAxes = fcn_INTERNAL_tileAxes(demoFigure, [areaBox(1)+(ith_shown-1)*tileWidth+4, areaBox(2)+areaBox(4)-topHeight, tileWidth-8, topHeight-24]);
	fcn_INTERNAL_drawShape(tileAxes, timing.Convex.Shape{shownNow(ith_shown)}, timing.Convex.Lines{shownNow(ith_shown)}, colors.Convex);
	fcn_INTERNAL_tileTitle(tileAxes, sprintf('%d corners', timing.Ncorners(shownNow(ith_shown))), sprintf('%.0f ms', 1000*timing.Convex.Seconds(shownNow(ith_shown))));
end
timeAxes = fcn_INTERNAL_tileAxes(demoFigure, [areaBox(1)+80 areaBox(2)+48 areaBox(3)-130 areaBox(4)-topHeight-70]);
allShown = [1 3 4 5];
plot(timeAxes, timing.Ncorners(shownNow), 1000*timing.Convex.Seconds(shownNow), '.-', 'Color', colors.Convex, 'LineWidth', 2.5, 'MarkerSize', 28);
set(timeAxes, 'XLim', [0 1.1*timing.Ncorners(allShown(end))], 'YLim', [0 1.2*max(1000*timing.Convex.Seconds(allShown))], 'XTickMode', 'auto', 'YTickMode', 'auto', 'FontSize', 11, 'Box', 'off', 'YGrid', 'on');
xlabel(timeAxes, 'corners of the shape');
ylabel(timeAxes, 'time (ms)');
stepLines = {};
end % Ends fcn_INTERNAL_drawFirst

%% fcn_INTERNAL_drawPrediction
function stepLines = fcn_INTERNAL_drawPrediction(demoAxes, timing)
% Three plots side by side: events, work per event, and the product
colors = fcn_INTERNAL_colors();
[demoFigure, ~, areaBox] = fcn_INTERNAL_slots(demoAxes, 0);
tileWidth = areaBox(3)/3;
positionOf = @(k) [areaBox(1)+(k-1)*tileWidth+58, areaBox(2)+50, tileWidth-74, areaBox(4)-110];
n = timing.Ncorners;

tileAxes = fcn_INTERNAL_tileAxes(demoFigure, positionOf(1));
plot(tileAxes, [0 n(end)], [0 n(end)], '-', 'Color', colors.Predicted, 'LineWidth', 2);
plot(tileAxes, n, timing.Convex.Nevents, '.', 'Color', colors.Convex, 'MarkerSize', 24);
set(tileAxes, 'XLim', [0 1.05*n(end)], 'YLim', [0 1.05*n(end)], 'XTickMode', 'auto', 'YTickMode', 'auto', 'Box', 'off', 'YGrid', 'on');
xlabel(tileAxes, 'corners n');
ylabel(tileAxes, 'events counted');
fcn_INTERNAL_tileTitle(tileAxes, 'How many events?', 'dots: the shapes of this demo; line: n');

tileAxes = fcn_INTERNAL_tileAxes(demoFigure, positionOf(2));
perEvent = 1000*timing.Convex.Seconds./timing.Convex.Nevents;
fine = linspace(1, n(end), 200);
plot(tileAxes, fine, 1000*timing.Convex.Fit.TimeOf(fine)./fine, '-', 'Color', colors.Predicted, 'LineWidth', 2);
plot(tileAxes, n, perEvent, '.', 'Color', colors.Convex, 'MarkerSize', 24);
set(tileAxes, 'XLim', [0 1.05*n(end)], 'YLim', [0 1.25*max(perEvent)], 'XTickMode', 'auto', 'YTickMode', 'auto', 'Box', 'off', 'YGrid', 'on');
xlabel(tileAxes, 'corners n');
ylabel(tileAxes, 'time per event (ms)');
fcn_INTERNAL_tileTitle(tileAxes, 'How much work at each?', 'a fixed cost, plus a share that grows with n');

tileAxes = fcn_INTERNAL_tileAxes(demoFigure, positionOf(3));
nLaw = linspace(1, 6, 200);
laws = {nLaw, nLaw.^2, nLaw.^3, 2.^(3*(nLaw-1))};
lawNames = {'n','n^2: predicted','n^3','2^n'};
labelAt = [5.9 6.3; 3.95 13; 3.3 29; 2.5 29];
labelSide = {'right','left','left','right'};
for ith_law = 1:4
	isPredicted = ith_law==2;
	lineColor = colors.Other;
	lineWidth = 1.75;
	if isPredicted
		lineColor = colors.Predicted;
		lineWidth = 3.5;
	end
	plot(tileAxes, nLaw, laws{ith_law}, '-', 'Color', lineColor, 'LineWidth', lineWidth);
	text(tileAxes, labelAt(ith_law,1), labelAt(ith_law,2), lawNames{ith_law}, 'Color', max(0,lineColor-0.15*~isPredicted), 'FontWeight', 'bold', 'FontSize', 11, 'HorizontalAlignment', labelSide{ith_law}, 'VerticalAlignment', 'middle');
end
set(tileAxes, 'XLim', [1 6.2], 'YLim', [0 32], 'XTick', 1:6, 'YTick', 0:10:30, 'Box', 'off', 'YGrid', 'on');
xlabel(tileAxes, 'corners, as a multiple');
ylabel(tileAxes, 'time, as a multiple');
fcn_INTERNAL_tileTitle(tileAxes, 'So in all: n x n', 'six times the corners: up to 36 times the time');
stepLines = {};
end % Ends fcn_INTERNAL_drawPrediction

%% fcn_INTERNAL_plotKinds
function fcn_INTERNAL_plotKinds(tileAxes, timing, kindNames, fontSize)
% Measured times as dots and the predictions as lines, on logarithmic scales
colors = fcn_INTERNAL_colors();
n = timing.Ncorners;
fine = logspace(log10(n(1)), log10(n(end)), 100);
set(tileAxes, 'XScale', 'log', 'YScale', 'log');
for ith_kind = 1:numel(kindNames)
	kind = timing.(kindNames{ith_kind});
	lineColor = colors.Predicted;
	if numel(kindNames)>1
		lineColor = colors.(kindNames{ith_kind});
	end
	plot(tileAxes, fine, 1000*kind.Fit.TimeOf(fine), '-', 'Color', lineColor, 'LineWidth', 2);
	plot(tileAxes, n, 1000*kind.Seconds, '.', 'Color', colors.(kindNames{ith_kind}), 'MarkerSize', 2*fontSize+2);
end
allTimes = 1000*[timing.Convex.Seconds timing.NonConvex.Seconds];
set(tileAxes, 'XLim', [0.85*n(1) 1.2*n(end)], 'YLim', [0.6*min(allTimes) 1.8*max(allTimes)], 'XTick', n(1:2:end), 'XTickLabel', string(n(1:2:end)), 'YTickMode', 'auto', 'FontSize', fontSize, 'Box', 'off', 'YGrid', 'on', 'YMinorGrid', 'off');
xlabel(tileAxes, 'corners of the shape');
ylabel(tileAxes, 'time (ms)');
end % Ends fcn_INTERNAL_plotKinds

%% fcn_INTERNAL_drawConvex
function stepLines = fcn_INTERNAL_drawConvex(demoAxes, timing)
% The convex times against the prediction, with two of the shapes beside
colors = fcn_INTERNAL_colors();
[demoFigure, ~, areaBox] = fcn_INTERNAL_slots(demoAxes, 0);
timeAxes = fcn_INTERNAL_tileAxes(demoFigure, [areaBox(1)+70 areaBox(2)+50 0.7*areaBox(3)-80 areaBox(4)-65]);
fcn_INTERNAL_plotKinds(timeAxes, timing, {'Convex'}, 11);
n = timing.Ncorners;
text(timeAxes, n(6), 1000*timing.Convex.Fit.TimeOf(n(6))/1.25, '  prediction (line)', 'Color', colors.Predicted, 'FontWeight', 'bold', 'FontSize', 12, 'VerticalAlignment', 'top');
text(timeAxes, n(3), 1000*timing.Convex.Seconds(3)*1.3, 'measured (dots)  ', 'Color', colors.Convex, 'FontWeight', 'bold', 'FontSize', 12, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
shown = [2 6];
for ith_shown = 1:2
	tileAxes = fcn_INTERNAL_tileAxes(demoFigure, [areaBox(1)+0.72*areaBox(3), areaBox(2)+(2-ith_shown)*areaBox(4)/2+6, 0.27*areaBox(3), areaBox(4)/2-34]);
	fcn_INTERNAL_drawShape(tileAxes, timing.Convex.Shape{shown(ith_shown)}, timing.Convex.Lines{shown(ith_shown)}, colors.Convex);
	fcn_INTERNAL_tileTitle(tileAxes, sprintf('%d corners', n(shown(ith_shown))), sprintf('%.0f ms', 1000*timing.Convex.Seconds(shown(ith_shown))));
end
stepLines = {};
end % Ends fcn_INTERNAL_drawConvex

%% fcn_INTERNAL_plotRatio
function fcn_INTERNAL_plotRatio(tileAxes, timing, fontSize)
% How many times longer the non-convex shape of each size took
colors = fcn_INTERNAL_colors();
ratios = timing.NonConvex.Seconds./timing.Convex.Seconds;
bar(tileAxes, 1:numel(ratios), ratios, 0.65, 'FaceColor', colors.NonConvex, 'FaceAlpha', 0.75, 'EdgeColor', 'none');
plot(tileAxes, [0.3 numel(ratios)+0.7], [1 1], '-', 'Color', colors.Convex, 'LineWidth', 3);
text(tileAxes, 1:numel(ratios), ratios, compose('%.1f', ratios), 'FontSize', fontSize, 'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
set(tileAxes, 'XLim', [0.3 numel(ratios)+0.7], 'YLim', [0 1.2*max(ratios)], 'XTick', 1:numel(ratios), 'XTickLabel', string(timing.Ncorners), 'YTickMode', 'auto', 'FontSize', fontSize, 'Box', 'off', 'YGrid', 'on');
xlabel(tileAxes, 'corners of the shape');
ylabel(tileAxes, 'time, convex = 1');
end % Ends fcn_INTERNAL_plotRatio

%% fcn_INTERNAL_drawBoth
function stepLines = fcn_INTERNAL_drawBoth(demoAxes, timing)
% A shape of each kind over the two kinds' times and their ratio
colors = fcn_INTERNAL_colors();
[demoFigure, ~, areaBox] = fcn_INTERNAL_slots(demoAxes, 0);
halfWidth = areaBox(3)/2;
topHeight = 0.36*areaBox(4);
shown = 4;
kindNames = {'Convex','NonConvex'};
kindTexts = {'convex','non-convex'};
for ith_kind = 1:2
	tileAxes = fcn_INTERNAL_tileAxes(demoFigure, [areaBox(1)+(ith_kind-1)*halfWidth+20, areaBox(2)+areaBox(4)-topHeight, halfWidth-40, topHeight-24]);
	fcn_INTERNAL_drawShape(tileAxes, timing.(kindNames{ith_kind}).Shape{shown}, timing.(kindNames{ith_kind}).Lines{shown}, colors.(kindNames{ith_kind}));
	fcn_INTERNAL_tileTitle(tileAxes, sprintf('%s, %d corners', kindTexts{ith_kind}, timing.Ncorners(shown)), sprintf('%.0f ms', 1000*timing.(kindNames{ith_kind}).Seconds(shown)));
end
lowHeight = areaBox(4) - topHeight - 72;
timeAxes = fcn_INTERNAL_tileAxes(demoFigure, [areaBox(1)+65 areaBox(2)+48 halfWidth-85 lowHeight]);
fcn_INTERNAL_plotKinds(timeAxes, timing, kindNames, 10);
ratioAxes = fcn_INTERNAL_tileAxes(demoFigure, [areaBox(1)+halfWidth+65 areaBox(2)+48 halfWidth-85 lowHeight]);
fcn_INTERNAL_plotRatio(ratioAxes, timing, 10);
stepLines = {};
end % Ends fcn_INTERNAL_drawBoth

%% fcn_INTERNAL_drawSummary
function stepLines = fcn_INTERNAL_drawSummary(demoAxes, timing)
% The two results side by side
[demoFigure, ~, areaBox] = fcn_INTERNAL_slots(demoAxes, 0);
halfWidth = areaBox(3)/2;
tileAxes = fcn_INTERNAL_tileAxes(demoFigure, [areaBox(1)+65 areaBox(2)+50 halfWidth-85 areaBox(4)-110]);
fcn_INTERNAL_plotKinds(tileAxes, timing, {'Convex'}, 10);
fcn_INTERNAL_tileTitle(tileAxes, 'Time grows toward corners squared', 'dots: measured; line: predicted from the code (panels 2, 3)');
tileAxes = fcn_INTERNAL_tileAxes(demoFigure, [areaBox(1)+halfWidth+65 areaBox(2)+50 halfWidth-85 areaBox(4)-110]);
fcn_INTERNAL_plotRatio(tileAxes, timing, 10);
fcn_INTERNAL_tileTitle(tileAxes, 'Non-convex shapes take longer', 'bars: non-convex; line: convex, the same number of corners (panel 4)');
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
	['     ' which('script_demo_VSkel_scaling')];
	'To open it, type:  edit script_demo_VSkel_scaling';
	'';
	'To time a skeleton of your own shape:';
	'     loops = fcn_VSkel_loadTestShape(''rooms and hallways'', NumRooms=20);';
	'     tic; [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1); toc';
	'';
	'What the code does at each event, and how it was made faster:';
	'     Documents/Documentation_VertexSkeleton_research_speed.md'};
fprintf(1, '\n');
fprintf(1, '%s\n', callLines{:});
fprintf(1, '\n');
end % Ends fcn_INTERNAL_printCalls
