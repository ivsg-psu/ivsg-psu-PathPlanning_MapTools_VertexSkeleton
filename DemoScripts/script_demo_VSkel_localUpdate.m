% script_demo_VSkel_localUpdate.m
% Demo: when a small part of a shape changes, how much of its skeleton
% changes, and can the rest be kept? It shows the main results of the
% local-update study of 2026-12-26: 648 edits. The update is a
% study's prototype, not a function of the library.
%
% How to run: first run script_demo_VSkel from the repo root (it puts
% this repo's folders on the path), then either choose this demo from its
% menu, or type:
%       script_demo_VSkel_localUpdate
% To open it at a given panel (the explanation file names panels), set
% demoStartPanel first, for example:
%       demoStartPanel = 3; script_demo_VSkel_localUpdate
%
% It shows its work in one figure of panels, with buttons along the bottom
% to go back and forward, and to play slower or faster
% (fcn_VSkel_demoPanels). It plays by itself, then waits until the figure is
% closed; then it prints where the study is, in the Command Window. Every
% skeleton and number is the study's own, read from
% Data/demoData_VSkel_localUpdate.mat (written by
% Studies/fcn_VSkel_studyLocalUpdateDemoData.m).
% Colours: the outline after the edit dark, before it dotted blue; paths of
% the skeleton that were kept gray, those found again orange.
% Explanation: Documents/Documentation_VSkel_DemoExplanation_localUpdate.md
%
% This script was written on 2026_12_26 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v1.0 (2026-12-06)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write: menu demo 13, the main results of the local-update study
%   % (VertexSkeleton W061, from the study W056)

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerPanel = 5;          % how long a still panel shows while playing
secondsPerStep = 0.3;         % how long each step of a moving panel shows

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
goalText = sprintf('%s: a small change to a shape changes only a small part of its skeleton', demoLabel);

%% The study's results
loadedData = load('demoData_VSkel_localUpdate.mat', 'demoData');
study = loadedData.demoData;
Ndrag = numel(study.Drag);

%% The panels
panels = struct('Lines', {}, 'Nsteps', {}, 'Seconds', {}, 'DrawFcn', {});
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 1: one corner of a shape has moved (dotted blue: the outline before). This is its new skeleton';
	'Did all of it have to be found again?'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawEdit(demoAxes, study.Examples(1), false));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 2: no. As the corner is pulled out, only the orange paths change; the gray ones stay as they were';
	'The update keeps the gray paths, and finds the orange ones, starting from the walls that moved'}, ...
	Ndrag, secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawEdit(demoAxes, study.Drag(stepIndex), true));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 3: four kinds of change, on four shapes: a corner, a notch, a pillar, a wall';
	'The change spreads from wall to wall until it meets paths that are as before. How far is not known in advance'}, ...
	1, secondsPerPanel+1, @(demoAxes, stepIndex) fcn_INTERNAL_drawExamples(demoAxes, study));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Panel 4: %d edits in the study. Every update gave the same skeleton as finding all of it again', study.Nedits);
	sprintf('In the middle case, %.0f%% of the skeleton changed, and the update did %.0f%% of the work', median(study.ChangedPercent), median(study.WorkPercent))}, ...
	1, secondsPerPanel+1, @(demoAxes, stepIndex) fcn_INTERNAL_drawWork(demoAxes, study));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Panel 5: the larger the outline, the more is saved: at %d corners, %.0f%% of the work', study.Growth.Ncorners(end), 100*study.Growth.WorkUpdate(end)/study.Growth.WorkFull(end));
	sprintf('Time is another matter: up to %d corners the update took longer than finding everything again', max(study.Growth.Ncorners(study.Growth.TimeRatio>1)))}, ...
	1, secondsPerPanel+1, @(demoAxes, stepIndex) fcn_INTERNAL_drawGrowth(demoAxes, study));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Summary: a local change stays local, and an update can be exact; it pays only on large outlines';
	'A study''s prototype, not in the library: it cannot yet handle exact right angles, where parallel walls meet'}, ...
	1, secondsPerPanel+5, @(demoAxes, stepIndex) fcn_INTERNAL_drawSummary(demoAxes, study));

%% Show the panels
fcn_VSkel_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VSkel_localUpdate', StartPanel=startPanel);

%% After the demo: where the work behind it is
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
colors.Outline = 0.2*[1 1 1];
colors.Before  = [0.10 0.42 0.85];
colors.Kept    = 0.65*[1 1 1];
colors.Changed = [0.92 0.42 0.08];
end % Ends fcn_INTERNAL_colors

%% fcn_INTERNAL_drawEdit
function stepLines = fcn_INTERNAL_drawEdit(demoAxes, example, flagShowChanged)
% One edit: the outline before and after, and the skeleton after it. With
% flagShowChanged, the paths that changed stand out; without, no path does
demoAxes.Toolbar.Visible = 'on'; % the tiles of the other panels turn it off
stepLines = {};
if flagShowChanged
	stepLines = {sprintf('%.0f%% of the skeleton changed; the update did %.0f%% of the work', example.ChangedPercent, example.WorkPercent)};
else
	example.Kept = [example.Kept; example.Changed];
	example.Changed = zeros(0,4);
end
fcn_INTERNAL_drawShape(demoAxes, example, 3);
viewLimits = fcn_INTERNAL_viewOf(example);
axis(demoAxes, 'equal');
axis(demoAxes, viewLimits);
xlabel(demoAxes, 'x (m)');
ylabel(demoAxes, 'y (m)');
end % Ends fcn_INTERNAL_drawEdit

%% fcn_INTERNAL_drawShape
function fcn_INTERNAL_drawShape(anyAxes, example, changedWidth)
% The paths, kept and changed, and the two outlines; the one before the edit
% lies under the other, so that it shows only where the shape has changed
colors = fcn_INTERNAL_colors();
plot(anyAxes, example.OutlineBefore(:,1), example.OutlineBefore(:,2), ':', 'Color', colors.Before, 'LineWidth', 1.75, 'HandleVisibility', 'off');
fcn_INTERNAL_drawPaths(anyAxes, example.Kept, colors.Kept, 1.25);
fcn_INTERNAL_drawPaths(anyAxes, example.Changed, colors.Changed, changedWidth);
plot(anyAxes, example.OutlineAfter(:,1), example.OutlineAfter(:,2), '-', 'Color', colors.Outline, 'LineWidth', 1.75, 'HandleVisibility', 'off');
end % Ends fcn_INTERNAL_drawShape

%% fcn_INTERNAL_drawPaths
function fcn_INTERNAL_drawPaths(anyAxes, paths, lineColor, lineWidth)
% Paths, [x1 y1 x2 y2] per row, as one line with gaps
gaps = nan(size(paths,1),1);
xValues = [paths(:,1) paths(:,3) gaps]';
yValues = [paths(:,2) paths(:,4) gaps]';
plot(anyAxes, xValues(:), yValues(:), '-', 'Color', lineColor, 'LineWidth', lineWidth, 'HandleVisibility', 'off');
end % Ends fcn_INTERNAL_drawPaths

%% fcn_INTERNAL_viewOf
function viewLimits = fcn_INTERNAL_viewOf(example)
% [xmin xmax ymin ymax] round both outlines, with a little room
allPoints = [example.OutlineBefore; example.OutlineAfter];
lowest = min(allPoints);
highest = max(allPoints);
margin = 0.05*max(highest - lowest);
viewLimits = [lowest(1)-margin highest(1)+margin lowest(2)-margin highest(2)+margin];
end % Ends fcn_INTERNAL_viewOf

%% fcn_INTERNAL_drawExamples
function stepLines = fcn_INTERNAL_drawExamples(demoAxes, study)
% The four examples, each with its numbers
[demoFigure, slotOf] = fcn_INTERNAL_slots(demoAxes, 40);
for ith_example = 1:4
	example = study.Examples(ith_example);
	tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(ith_example));
	fcn_INTERNAL_drawShape(tileAxes, example, 2.5);
	fcn_INTERNAL_tileView(tileAxes, fcn_INTERNAL_viewOf(example));
	fcn_INTERNAL_tileTitle(tileAxes, [upper(example.Name(1)) example.Name(2:end)], ...
		sprintf('%.0f%% of the skeleton changed; %.0f%% of the work', example.ChangedPercent, example.WorkPercent));
end
stepLines = {};
end % Ends fcn_INTERNAL_drawExamples

%% fcn_INTERNAL_drawWork
function stepLines = fcn_INTERNAL_drawWork(demoAxes, study)
% Every edit of the study as a dot, in axes of their own
[demoFigure, ~, areaBox] = fcn_INTERNAL_slots(demoAxes, 0);
workAxes = fcn_INTERNAL_tileAxes(demoFigure, [areaBox(1)+70 areaBox(2)+50 areaBox(3)-110 areaBox(4)-65]);
fcn_INTERNAL_plotWork(workAxes, study, 12);
stepLines = {};
end % Ends fcn_INTERNAL_drawWork

%% fcn_INTERNAL_plotWork
function fcn_INTERNAL_plotWork(workAxes, study, fontSize)
% How much of the skeleton changed against how much work the update did
colors = fcn_INTERNAL_colors();
scatter(workAxes, study.ChangedPercent, study.WorkPercent, 3*fontSize, colors.Changed, 'filled', 'MarkerFaceAlpha', 0.4);
plot(workAxes, [0 100], [100 100], '--', 'Color', colors.Outline, 'LineWidth', 1.25);
text(workAxes, 99, 101, 'finding everything again', 'Color', colors.Outline, 'FontSize', fontSize-1, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
set(workAxes, 'XLim', [0 100], 'YLim', [0 112], 'XTick', 0:20:100, 'YTick', 0:20:100, 'FontSize', fontSize-1, 'Box', 'off', 'XGrid', 'on', 'YGrid', 'on');
xlabel(workAxes, 'part of the skeleton that changed (% of its length)');
ylabel(workAxes, 'work of the update (%)');
end % Ends fcn_INTERNAL_plotWork

%% fcn_INTERNAL_drawGrowth
function stepLines = fcn_INTERNAL_drawGrowth(demoAxes, study)
% The work against the size of the outline, in axes of their own
[demoFigure, ~, areaBox] = fcn_INTERNAL_slots(demoAxes, 0);
growthAxes = fcn_INTERNAL_tileAxes(demoFigure, [areaBox(1)+80 areaBox(2)+50 areaBox(3)-120 areaBox(4)-65]);
fcn_INTERNAL_plotGrowth(growthAxes, study.Growth, 12);
stepLines = {};
end % Ends fcn_INTERNAL_drawGrowth

%% fcn_INTERNAL_plotGrowth
function fcn_INTERNAL_plotGrowth(growthAxes, growth, fontSize)
% Work of a full run and of the update, both on logarithmic scales
colors = fcn_INTERNAL_colors();
set(growthAxes, 'XScale', 'log', 'YScale', 'log');
plot(growthAxes, growth.Ncorners, growth.WorkFull, '.-', 'Color', colors.Outline, 'LineWidth', 2.5, 'MarkerSize', 18);
plot(growthAxes, growth.Ncorners, growth.WorkUpdate, '.-', 'Color', colors.Changed, 'LineWidth', 2.5, 'MarkerSize', 18);
text(growthAxes, growth.Ncorners(end-1), growth.WorkFull(end-1), 'finding everything again  ', 'Color', colors.Outline, 'FontWeight', 'bold', 'FontSize', fontSize, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
text(growthAxes, growth.Ncorners(end), growth.WorkUpdate(end)/2.5, 'the update', 'Color', colors.Changed, 'FontWeight', 'bold', 'FontSize', fontSize, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
set(growthAxes, 'XLim', [20 460], 'YLim', [30 2E5], 'XTick', growth.Ncorners, 'YTick', 10.^(2:5), 'FontSize', fontSize-1, 'Box', 'off', 'YGrid', 'on', 'YMinorGrid', 'off');
xlabel(growthAxes, 'corners of the outline');
ylabel(growthAxes, 'tests made');
end % Ends fcn_INTERNAL_plotGrowth

%% fcn_INTERNAL_drawSummary
function stepLines = fcn_INTERNAL_drawSummary(demoAxes, study)
% Four claims, each with its picture and a number that shows it
[demoFigure, slotOf] = fcn_INTERNAL_slots(demoAxes, 40);

example = study.Examples(4);
tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(1));
fcn_INTERNAL_drawShape(tileAxes, example, 2.5);
fcn_INTERNAL_tileView(tileAxes, fcn_INTERNAL_viewOf(example));
fcn_INTERNAL_tileTitle(tileAxes, 'A local change stays local', sprintf('%s: %.0f%% of the skeleton changes (panels 2, 3)', example.Name, example.ChangedPercent));

colors = fcn_INTERNAL_colors();
tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(2) + [150 34 -180 -34]);
barh(tileAxes, 1, study.NsameAsFull, 0.55, 'FaceColor', colors.Kept, 'EdgeColor', 'none');
barh(tileAxes, 2, study.NsameAsLibrary, 0.55, 'FaceColor', colors.Kept, 'EdgeColor', 'none');
text(tileAxes, 10, 1, sprintf('%d of %d', study.NsameAsFull, study.Nedits), 'FontSize', 10, 'FontWeight', 'bold');
text(tileAxes, 10, 2, sprintf('%d of %d checked', study.NsameAsLibrary, study.Nchecked), 'FontSize', 10, 'FontWeight', 'bold');
set(tileAxes, 'YDir', 'reverse', 'XLim', [0 study.Nedits], 'YLim', [0.4 2.6], 'YTick', [1 2], 'YTickLabel', {'as a full run','as the library'}, 'XTick', [0 200 400 600], 'FontSize', 9, 'Box', 'off');
xlabel(tileAxes, 'edits');
fcn_INTERNAL_tileTitle(tileAxes, 'The update is exact', 'every result compared was the same (panel 4)');

tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(3) + [55 34 -60 -34]);
fcn_INTERNAL_plotGrowth(tileAxes, study.Growth, 9);
fcn_INTERNAL_tileTitle(tileAxes, 'Large outlines save most work', sprintf('%.0f%% of the work at %d corners (panel 5)', 100*study.Growth.WorkUpdate(end)/study.Growth.WorkFull(end), study.Growth.Ncorners(end)));

tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(4) + [50 34 -55 -34]);
barColors = repmat(colors.Kept, numel(study.Growth.TimeRatio), 1);
barColors(study.Growth.TimeRatio>1,:) = repmat(colors.Changed, nnz(study.Growth.TimeRatio>1), 1);
for ith_size = 1:numel(study.Growth.TimeRatio)
	bar(tileAxes, ith_size, study.Growth.TimeRatio(ith_size), 0.6, 'FaceColor', barColors(ith_size,:), 'EdgeColor', 'none');
	text(tileAxes, ith_size, study.Growth.TimeRatio(ith_size), sprintf('%.1f', study.Growth.TimeRatio(ith_size)), 'FontSize', 9, 'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
end
plot(tileAxes, [0.4 5.6], [1 1], '--', 'Color', colors.Outline, 'LineWidth', 1.25);
set(tileAxes, 'XLim', [0.4 numel(study.Growth.TimeRatio)+0.6], 'YLim', [0 1.2*max(study.Growth.TimeRatio)], 'XTick', 1:numel(study.Growth.TimeRatio), 'XTickLabel', string(study.Growth.Ncorners), 'YTick', 0:3, 'FontSize', 9, 'Box', 'off');
xlabel(tileAxes, 'corners of the outline');
ylabel(tileAxes, 'time, full run = 1');
fcn_INTERNAL_tileTitle(tileAxes, 'Small outlines gain no time', 'orange: slower than finding everything again (panel 5)');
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
% Prints, after the demo, where its commands and the study behind it are
callLines = {
	'The commands of this demo are in the script:';
	['     ' which('script_demo_VSkel_localUpdate')];
	'To open it, type:  edit script_demo_VSkel_localUpdate';
	'';
	'The update is a study''s prototype, not a function of the library. Today, after an edit,';
	'find the skeleton again (about 0.2 s at 200 corners):';
	'     [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);';
	'';
	'The study behind the numbers (about 2 minutes to run again):';
	'     Studies/script_study_VSkel_localUpdate.m';
	'     Documents/Documentation_VertexSkeleton_research_locality.md, sections 6 and 7'};
fprintf(1, '\n');
fprintf(1, '%s\n', callLines{:});
fprintf(1, '\n');
end % Ends fcn_INTERNAL_printCalls
