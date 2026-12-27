% script_test_fcn_VSkel_plotLabels.m
% tests fcn_VSkel_plotLabels.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the code (VertexSkeleton W020, D040-D043)
% - the cut label's fixed width and place below the drawing (TEST 20003),
%   % and LabelShrink (TEST 20007; the errors case is now 20008) (T010,
%   % D044)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST cases for lines no test ran (coverage, VertexSkeleton W014):
%   % 20009 (more wrong inputs are errors), 20010 (where the labels go
%   % without the Axes option) and 20011 (a point, and edges of no length,
%   % worked out by hand)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - 20004: no warning past the first outward event, except for a weighted
%   % skeleton; new 20012, labels on a shape grown past its outward events
%   % (VertexSkeleton W070)

% TO-DO:
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - BUG case 90001: walls on one line but in different places keep their
%   % own numbers with 'inherit' (B032, Q124 B)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Set up the workspace
close all

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1
%
% Each DEMO case is written to be copied: the call is on its own line,
% exactly as a person would type it, with a comment explaining each input.
% Anything only the test needs is marked "For automatic testing only".
% Checks that need captured output (evalc) or hidden setup go in the TEST
% cases below, never here.

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: An L-shaped room, labelled at a cut of 0.4 m
figNum = 10001;
titleString = sprintf('DEMO case: An L-shaped room, labelled at a cut of 0.4 m');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The room, its skeleton, and the drawing the labels go on
vertices = [0 0; 4 0; 4 1.5; 1.5 1.5; 1.5 3; 0 3; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);
fcn_INTERNAL_drawShapeAt(figHandle, cut_distance, vertexSkeleton, 0.4);

% The call, exactly as you would type it:
%   cut_distance, vertexSkeleton - the skeleton found above
%   0.4          - the cut the shape is drawn at
%   VertexLabels - true: label the corners V_1, V_2, ... (default style)
%   EdgeLabels   - true: label the edges E_1, E_2, ...
%   CutLabel     - 'both': show the cut c and the expansion e
%   FigNum       - the figure to draw in
textHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0.4, VertexLabels=true, EdgeLabels=true, CutLabel='both', FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types and sizes
assert(isstruct(textHandles) && all(isfield(textHandles,{'Vertex','Edge','Cut'})));
assert(numel(textHandles.Vertex)==6 && numel(textHandles.Edge)==6 && numel(textHandles.Cut)==1);

% Check variable values: the original corners and walls, numbered 1 to 6
assert(isequal(sort([textHandles.Vertex.UserData])', (1:6)'));
assert(isequal(sort([textHandles.Edge.UserData])', (1:6)'));
assert(strcmp(textHandles.Vertex(1).String, 'V_{1}'));

% Make sure plot opened up: this case's figure has axes in it. (Do not
% check gcf: in hidden runs MATLAB can make an earlier figure current.)
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: Labels that ride on the shrinking shape
figNum = 10002;
titleString = sprintf('DEMO case: Labels that ride on the shrinking shape');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% A 4 x 2 rectangle: at a cut of 1 its left corners (V_1, V_4) meet, and
% so do its right ones (V_2, V_3); a line segment is left
vertices = [0 0; 4 0; 4 2; 0 2; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);
fcn_INTERNAL_drawShapeAt(figHandle, cut_distance, vertexSkeleton, 1);

% The call, exactly as you would type it:
%   1             - the cut, where the corners have met
%   LabelTracking - 'inherit': a merged corner takes the smallest number
%                   of the corners that met; an edge keeps its wall's
textHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 1, VertexLabels=true, EdgeLabels=true, LabelTracking='inherit', FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% The merged corners are V_1 (from 1 and 4) and V_2 (from 2 and 3); the
% segment's two edges lie on the bottom wall E_1 and the top wall E_3
assert(isequal(sort([textHandles.Vertex.UserData])', [1; 2]));
assert(isequal(sort([textHandles.Edge.UserData])', [1; 3]));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


%% Check assertions for basic path operations and function testing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                              _   _
%      /\                     | | (_)
%     /  \   ___ ___  ___ _ __| |_ _  ___  _ __  ___
%    / /\ \ / __/ __|/ _ \ '__| __| |/ _ \| '_ \/ __|
%   / ____ \\__ \__ \  __/ |  | |_| | (_) | | | \__ \
%  /_/    \_\___/___/\___|_|   \__|_|\___/|_| |_|___/
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Assertions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST cases\n');

%% TEST case: Original labels sit outside and do not move with the cut
figNum = 20001;
titleString = sprintf('TEST case: Original labels sit outside and do not move with the cut');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);
axesHandle = axes(figHandle);

vertices = [0 0; 4 0; 4 1.5; 1.5 1.5; 1.5 3; 0 3; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);
atStart = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0, VertexLabels=true, EdgeLabels=true, Axes=axesHandle);
atCut = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0.6, VertexLabels=true, EdgeLabels=true, Axes=axesHandle);
startPlaces = vertcat(atStart.Vertex.Position, atStart.Edge.Position);
cutPlaces = vertcat(atCut.Vertex.Position, atCut.Edge.Position);
assert(max(abs(startPlaces(:) - cutPlaces(:))) < 1E-12);
% Every label is outside the room
assert(~any(inpolygon(startPlaces(:,1), startPlaces(:,2), vertices(:,1), vertices(:,2))));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Inherited numbers stay in range and edges keep their wall
figNum = 20002;
titleString = sprintf('TEST case: Inherited numbers stay in range and edges keep their wall');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);
axesHandle = axes(figHandle);

% The floor plan, labelled in the middle of every depth: every corner and
% edge has a number from the original ones, and every edge is parallel to
% (and in the same direction as) the original wall its number names
loops = fcn_VSkel_loadTestShape('showcase floor plan');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
originalPiece = vertexSkeleton(1).polytope(1);
Ncorners = size(originalPiece.Vertices,1);
wallDirections = originalPiece.Vertices(originalPiece.Faces(:,2),:) - originalPiece.Vertices(originalPiece.Faces(:,1),:);
wallDirections = wallDirections./sqrt(sum(wallDirections.^2,2));
for ith_depth = 1:numel(cut_distance)-1
    middleCut = (cut_distance(ith_depth) + cut_distance(ith_depth+1))/2;
    cla(axesHandle);
    labelHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, middleCut, VertexLabels=true, EdgeLabels=true, ...
        LabelTracking='inherit', Axes=axesHandle);
    cornerNumbers = [labelHandles.Vertex.UserData];
    assert(all(cornerNumbers>=1 & cornerNumbers<=Ncorners & cornerNumbers==round(cornerNumbers)));
    Nedges = sum(arrayfun(@(onePiece) size(onePiece.Faces,1), vertexSkeleton(ith_depth).polytope));
    assert(numel(labelHandles.Edge)==Nedges);   % every edge of this depth found its wall
    % Each edge label sits beside an edge parallel to its wall: check by
    % rebuilding the edges of this depth in order
    edgeIndex = 0;
    for ith_piece = 1:numel(vertexSkeleton(ith_depth).polytope)
        thisPiece = vertexSkeleton(ith_depth).polytope(ith_piece);
        for ith_face = 1:size(thisPiece.Faces,1)
            edgeIndex = edgeIndex + 1;
            edgeVector = thisPiece.Vertices(thisPiece.Faces(ith_face,2),:) - thisPiece.Vertices(thisPiece.Faces(ith_face,1),:);
            wallNumber = labelHandles.Edge(edgeIndex).UserData;
            assert(dot(edgeVector/norm(edgeVector), wallDirections(wallNumber,:)) > 1 - 1E-6);
        end
    end
end

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: The cut label, plain and worded, and a shared zero cut
figNum = 20003;
titleString = sprintf('TEST case: The cut label, plain and worded, and a shared zero cut');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);
axesHandle = axes(figHandle);

% A 4 x 2 rectangle shrinks away at its last event; e counts back from it
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 4 0; 4 2; 0 2; 0 0], FigNum=-1);
lastCut = cut_distance(end);
labelHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0.25, CutLabel='both', Axes=axesHandle);
shownValues = sscanf(labelHandles.Cut.String, 'c = %f m,  e = %f m');
assert(max(abs(shownValues - [0.25; lastCut - 0.25])) < 1E-9);
labelHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0.25, CutLabel='both', CutLabelFormat='worded', Axes=axesHandle);
shownValues = sscanf(labelHandles.Cut.String, 'cut = %f m,  expansion = %f m');
assert(max(abs(shownValues - [0.25; lastCut - 0.25])) < 1E-9);
labelHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0.25, CutLabel='cut', Axes=axesHandle);
assert(startsWith(labelHandles.Cut.String, 'c = ') && ~contains(labelHandles.Cut.String, 'e ='));
% A field of shapes may count e from a later cut, so this shape's e is
% below 0 until the field's e passes it
labelHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0.25, CutLabel='expansion', ExpansionZeroCut=0.1, Axes=axesHandle);
assert(abs(sscanf(labelHandles.Cut.String, 'e = %f m') - (-0.15)) < 1E-9);
% One width for every value in a range, so the words never move (T010):
% the same length at cuts from -1 to 3, the minus sign in a kept place
labelStrings = cell(1,4);
testCuts = [-1 -0.3 0.25 3];
for ith_cut = 1:numel(testCuts)
    labelHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, testCuts(ith_cut), CutLabel='both', ...
        CutLabelRange=[-1 4], Axes=axesHandle);
    labelStrings{ith_cut} = labelHandles.Cut.String;
end
assert(all(strlength(string(labelStrings)) == strlength(string(labelStrings{1}))));
assert(isequal(strfind(labelStrings{2}, 'e ='), strfind(labelStrings{3}, 'e =')));
% Below the drawing, centred, no border, in a fixed-width font
assert(labelHandles.Cut.Position(2) < 0 && strcmp(labelHandles.Cut.HorizontalAlignment, 'center'));
assert(strcmp(labelHandles.Cut.EdgeColor, 'none') && strcmp(labelHandles.Cut.FontName, 'FixedWidth'));
% No labels asked for: nothing drawn
labelHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0.25, Axes=axesHandle);
assert(isempty(labelHandles.Vertex) && isempty(labelHandles.Edge) && isempty(labelHandles.Cut));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Cuts past the last event and below 0
figNum = 20004;
titleString = sprintf('TEST case: Cuts past the last event and below 0');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);
axesHandle = axes(figHandle);

% A U-shape (its first outward event is at -0.5)
vertices = [0 0; 3 0; 3 3; 2 3; 2 1; 1 1; 1 3; 0 3; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);
% Past the last event the shape is gone: only the cut label, with e < 0
labelHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, cut_distance(end)+1, VertexLabels=true, ...
    LabelTracking='inherit', CutLabel='expansion', Axes=axesHandle);
assert(isempty(labelHandles.Vertex));
assert(abs(sscanf(labelHandles.Cut.String, 'e = %f m') - (-1)) < 1E-9);
% Below 0, inherited labels move outward with the corners, with no warning
% before the first outward event...
lastwarn('');
grownLabels = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, -0.3, VertexLabels=true, LabelTracking='inherit', Axes=axesHandle);
startLabels = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0, VertexLabels=true, LabelTracking='inherit', Axes=axesHandle);
assert(isempty(lastwarn));
grownPlaces = vertcat(grownLabels.Vertex.Position);
startPlaces = vertcat(startLabels.Vertex.Position);
firstPiece = vertexSkeleton(1).polytope(1);
assert(max(max(abs(grownPlaces(:,1:2) - (startPlaces(:,1:2) - 0.3*firstPiece.vector_direction_of_unit_cut)))) < 1E-12);
% ...nor past it (W070; TEST case 20012 checks where they go then)
fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, -0.6, VertexLabels=true, LabelTracking='inherit', Axes=axesHandle);
assert(isempty(lastwarn));
% A weighted skeleton is exact only up to its first outward event: one
% warning past it
[weightedCuts, weightedSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton(vertices, Weights=2*ones(1,8), FigNum=-1);
warningState = warning('off','VSkel:plotLabels:pastFirstOutwardEvent');
lastwarn('');
fcn_VSkel_plotLabels(weightedCuts, weightedSkeleton, -0.6, VertexLabels=true, LabelTracking='inherit', Axes=axesHandle);
[~, warningID] = lastwarn;
warning(warningState);
assert(strcmp(warningID, 'VSkel:plotLabels:pastFirstOutwardEvent'));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Style structures: form, side and text properties
figNum = 20005;
titleString = sprintf('TEST case: Style structures: form, side and text properties');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);
axesHandle = axes(figHandle);

vertices = [0 0; 4 0; 4 1.5; 1.5 1.5; 1.5 3; 0 3; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);
labelHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0, Axes=axesHandle, ...
    VertexLabels=struct('Form','plain','FontSize',14,'BackgroundColor',[1 1 1]), ...
    EdgeLabels=struct('Side','inside','Color',[0 0 1]));
assert(strcmp(labelHandles.Vertex(1).String, '1'));
assert(labelHandles.Vertex(1).FontSize==14 && isequal(labelHandles.Vertex(1).BackgroundColor,[1 1 1]));
assert(isequal(labelHandles.Edge(1).Color,[0 0 1]));
% Default colours: corners the skeleton's orange, edges black
labelHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0, VertexLabels=true, EdgeLabels=true, Axes=axesHandle);
assert(isequal(labelHandles.Vertex(1).Color,[0.9 0.4 0.1]) && isequal(labelHandles.Edge(1).Color,[0 0 0]));
% Inside edge labels are inside the room
insideLabels = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0, EdgeLabels=struct('Side','inside'), Axes=axesHandle);
insidePlaces = vertcat(insideLabels.Edge.Position);
assert(all(inpolygon(insidePlaces(:,1), insidePlaces(:,2), vertices(:,1), vertices(:,2))));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: LabelShrink makes riding labels smaller, never below the minimum
figNum = 20007;
titleString = sprintf('TEST case: LabelShrink makes riding labels smaller, never below the minimum');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);
axesHandle = axes(figHandle);

% A 4 x 2 rectangle: at a cut of 0.9 it is 2.2 x 0.2, about half its size
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 4 0; 4 2; 0 2; 0 0], FigNum=-1);
atStart = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0, VertexLabels=true, EdgeLabels=true, LabelTracking='inherit', LabelShrink=true, Axes=axesHandle);
assert(all([atStart.Vertex.FontSize atStart.Edge.FontSize]==9));
shrunk = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0.9, VertexLabels=true, EdgeLabels=true, LabelTracking='inherit', LabelShrink=true, Axes=axesHandle);
assert(all([shrunk.Vertex.FontSize shrunk.Edge.FontSize] < 9) && all([shrunk.Vertex.FontSize shrunk.Edge.FontSize] >= 7));
% A minimum given holds, smaller or larger than the default 7
shrunk = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0.9, VertexLabels=true, LabelTracking='inherit', LabelShrink=5, Axes=axesHandle);
assert(all([shrunk.Vertex.FontSize] >= 5) && any([shrunk.Vertex.FontSize] < 7));
shrunk = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0.9, VertexLabels=true, LabelTracking='inherit', LabelShrink=8, Axes=axesHandle);
assert(all([shrunk.Vertex.FontSize] >= 8));
% Labels on the original shape never shrink
heldLabels = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0.9, VertexLabels=true, LabelTracking='original', LabelShrink=true, Axes=axesHandle);
assert(all([heldLabels.Vertex.FontSize]==9));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Wrong options are errors that say what is wrong
figNum = 20008;
titleString = sprintf('TEST case: Wrong options are errors that say what is wrong');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);
axesHandle = axes(figHandle);

[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 4 0; 4 2; 0 2; 0 0], FigNum=-1);
badCases = {
    {'VertexLabels', struct('Side','inside')},  'Side is for EdgeLabels only';
    {'EdgeLabels', struct('Colour',[1 0 0])},    'field Colour';
    {'EdgeLabels', struct('Form','fancy')},     'Form must be';
    {'CutLabel', 'all'},                        'CutLabel option';
    {'LabelTracking', 'renumber'},              'LabelTracking option';
    {'VertexLabels', 'yes'},                    'false, true, or a style structure'};
for ith_case = 1:size(badCases,1)
    flag_errored = false;
    try
        fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0.5, badCases{ith_case,1}{:}, 'Axes', axesHandle);
    catch ME
        flag_errored = true;
        assert(contains(ME.message, badCases{ith_case,2}));
    end
    assert(flag_errored);
end

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: More wrong inputs are errors with their own identifiers
% (VertexSkeleton W014: the checks no case reached)
figNum = 20009;
titleString = sprintf('TEST case: More wrong inputs are errors with their own identifiers');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);
axes(figHandle); % the case's axes (every call below stops before drawing)

[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 4 0; 4 2; 0 2; 0 0], FigNum=-1);
% Each case: the whole argument list, and the error identifier expected
badCases = {
    {cut_distance, struct('pieces',1), 0.5},                                   'VSkel:plotLabels:badSkeleton';
    {cut_distance, vertexSkeleton, [0.5 0.6]},                                  'VSkel:plotLabels:badCut';
    {cut_distance, vertexSkeleton, 0.5, 'CutLabelFormat', 'fancy'},             'VSkel:plotLabels:badOption';
    {cut_distance, vertexSkeleton, 0.5, 'CutLabelRange', [0 1 2]},              'VSkel:plotLabels:badOption';
    {cut_distance, vertexSkeleton, 0.5, 'LabelShrink', -1},                     'VSkel:plotLabels:badOption';
    {cut_distance, vertexSkeleton, 0.5, 'ExpansionZeroCut', [1 2]},             'VSkel:plotLabels:badOption';
    {cut_distance, vertexSkeleton, 0.5, 'Axes', 7},                             'VSkel:plotLabels:badOption';
    {cut_distance, vertexSkeleton, 0.5, 'EdgeLabels', struct('Side','left')},   'VSkel:plotLabels:badStyle';
    {cut_distance, vertexSkeleton, 0.5, 'VertexLabels', struct('Offset',-1)},   'VSkel:plotLabels:badStyle'};
for ith_case = 1:size(badCases,1)
    flag_errored = false;
    try
        fcn_VSkel_plotLabels(badCases{ith_case,1}{:});
    catch ME
        flag_errored = true;
        assert(strcmp(ME.identifier, badCases{ith_case,2}));
    end
    assert(flag_errored);
end

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Where the labels go without the Axes option
% FigNum given: into that figure's axes, made if it has none. Neither
% given: into the current axes
figNum = 20010;
titleString = sprintf('TEST case: Where the labels go without the Axes option');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 4 0; 4 2; 0 2; 0 0], FigNum=-1);

% The figure has no axes yet: the function makes them
labelHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0, VertexLabels=true, FigNum=figNum);
madeAxes = findobj(figHandle,'Type','axes');
assert(isscalar(madeAxes));
assert(all(arrayfun(@(oneLabel) isequal(oneLabel.Parent, madeAxes), labelHandles.Vertex)));

% No Axes and no FigNum: the current axes (made current here by handle)
otherAxes = axes(figHandle, 'Position', [0.6 0.6 0.3 0.3]);
set(groot, 'CurrentFigure', figHandle);
set(figHandle, 'CurrentAxes', otherAxes);
labelHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0, EdgeLabels=true);
assert(numel(labelHandles.Edge)==4);
assert(all(arrayfun(@(oneLabel) isequal(oneLabel.Parent, otherAxes), labelHandles.Edge)));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: A point, and edges of no length, worked out by hand
% Skeletons written by hand (VertexSkeleton W014).
% * A single point at (2,3): the shape has no size, so the label offset is
%   % measured against a size of 1: its label sits 0.06 up and right of it,
%   % along [1 1]/sqrt(2) (a point has no direction of its own).
% * A 2 x 2 square with the corner (2,0) listed twice (corners 2 and 3), so
%   % edge 2 has no length, at two depths (cuts 0 and 0.5). Edge 2 gets no
%   % label, with the original numbers (at cut 0) or the inherited ones (at
%   % cut 0.5, the second depth). Inherited, the
%   % two copies of the corner both take the smaller number, 2, and the
%   % other edges keep their walls' numbers 1, 3, 4, 5.
figNum = 20011;
titleString = sprintf('TEST case: A point, and edges of no length, worked out by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);
axesHandle = axes(figHandle);

% The point
clear pointSkeleton
pointSkeleton(1).polytope(1).Vertices = [2 3];
pointSkeleton(1).polytope(1).Faces = zeros(0,2);
pointSkeleton(1).polytope(1).vector_direction_of_unit_cut = [0 0];
labelHandles = fcn_VSkel_plotLabels(0, pointSkeleton, 0, VertexLabels=true, Axes=axesHandle);
assert(isscalar(labelHandles.Vertex));
assert(max(abs(labelHandles.Vertex.Position(1:2) - ([2 3] + 0.06*[1 1]/sqrt(2))))<1E-12);

% The square with a repeated corner, at two depths
clear squareSkeleton
squareVertices = [0 0; 2 0; 2 0; 2 2; 0 2];
squareFaces = [1 2; 2 3; 3 4; 4 5; 5 1];
squareCuts = [1 1; -1 1; -1 1; -1 -1; 1 -1];
squareSkeleton(1).polytope(1).Vertices = squareVertices;
squareSkeleton(1).polytope(1).Faces = squareFaces;
squareSkeleton(1).polytope(1).vector_direction_of_unit_cut = squareCuts;
squareSkeleton(2).polytope(1).Vertices = squareVertices + 0.5*squareCuts;
squareSkeleton(2).polytope(1).Faces = squareFaces;
squareSkeleton(2).polytope(1).vector_direction_of_unit_cut = squareCuts;
squareCutDistance = [0; 0.5];

originalLabels = fcn_VSkel_plotLabels(squareCutDistance, squareSkeleton, 0, VertexLabels=true, EdgeLabels=true, Axes=axesHandle);
assert(isequal(sort([originalLabels.Edge.UserData]), [1 3 4 5]));
assert(isequal(sort([originalLabels.Vertex.UserData]), 1:5));
inheritedLabels = fcn_VSkel_plotLabels(squareCutDistance, squareSkeleton, 0.5, VertexLabels=true, EdgeLabels=true, ...
    LabelTracking='inherit', Axes=axesHandle);
assert(isequal(sort([inheritedLabels.Edge.UserData]), [1 3 4 5]));
assert(isequal(sort([inheritedLabels.Vertex.UserData]), [1 2 2 4 5]));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Labels on a shape grown past its outward events
% (VertexSkeleton W070)
figNum = 20012;
titleString = sprintf('TEST case: Labels on a shape grown past its outward events');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);
axesHandle = axes(figHandle);

% The U of TEST case 20004, by hand: its gap (corners 4 to 7, walls 4 to 6)
% closes at -0.5. There corners 4 and 7 meet at (1.5, 3.5) and 5 and 6 at the
% gap's bottom, which goes with it. At -1 the shape is the square from -1 to
% 4, with corners 1, 2, 3 and 8, and corner 4 (the smaller of 4 and 7)
% between the two parts of its top, which keep the numbers 3 and 7
vertices = [0 0; 3 0; 3 3; 2 3; 2 1; 1 1; 1 3; 0 3; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);
noOffset = struct('Offset',0);   % each label right on its corner or wall
labelHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, -1, VertexLabels=noOffset, EdgeLabels=noOffset, ...
    LabelTracking='inherit', Axes=axesHandle);
cornerTable = sortrows([vertcat(labelHandles.Vertex.UserData) vertcat(labelHandles.Vertex.Position)]);
assert(max(max(abs(cornerTable(:,1:3) - [1 -1 -1; 2 4 -1; 3 4 4; 4 1.5 4; 8 -1 4]))) < 1E-9);
wallTable = sortrows([vertcat(labelHandles.Edge.UserData) vertcat(labelHandles.Edge.Position)]);
assert(max(max(abs(wallTable(:,1:3) - [1 1.5 -1; 2 4 1.5; 3 2.75 4; 7 0.25 4; 8 -1 1.5]))) < 1E-9);
% Labels held on the original shape do not move or go
labelHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, -1, VertexLabels=noOffset, EdgeLabels=true, ...
    LabelTracking='original', Axes=axesHandle);
heldPlaces = vertcat(labelHandles.Vertex.Position);
assert(max(max(abs(heldPlaces(:,1:2) - vertexSkeleton(1).polytope(1).Vertices))) < 1E-12);
assert(numel(labelHandles.Edge)==8);
% The outward skeleton found once and passed in gives the same labels
[outwardCuts, outwardSkeleton] = fcn_VSkel_outwardSkeleton(vertexSkeleton, 1);
passedHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, -1, VertexLabels=noOffset, LabelTracking='inherit', ...
    OutwardSkeleton=struct('Cuts',outwardCuts,'Skeleton',outwardSkeleton), Axes=axesHandle);
assert(isequal(sortrows([vertcat(passedHandles.Vertex.UserData) vertcat(passedHandles.Vertex.Position)]), cornerTable));

% The two rooms and the horse (31 outward events or fewer), at growths from a
% little to 3 times their size. Every wall moves out by exactly the growth, so
% the middle of the edge numbered k must lie on original wall k's line moved
% out that far; and no corner has a number that is not an original one
for shapeName = {'two rooms','drawn horse'}
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(fcn_VSkel_loadTestShape(shapeName{1}, FigNum=-1), FigNum=-1);
    firstPiece = vertexSkeleton(1).polytope(1);
    wallStarts = firstPiece.Vertices(firstPiece.Faces(:,1),:);
    wallVectors = firstPiece.Vertices(firstPiece.Faces(:,2),:) - wallStarts;
    outwardNormals = [wallVectors(:,2) -wallVectors(:,1)]./sqrt(sum(wallVectors.^2,2));
    shapeSize = max(max(firstPiece.Vertices) - min(firstPiece.Vertices));
    for growth = shapeSize*[0.01 0.05 0.2 1 3]
        cla(axesHandle);
        labelHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, -growth, VertexLabels=noOffset, EdgeLabels=noOffset, ...
            LabelTracking='inherit', Axes=axesHandle);
        wallNumbers = vertcat(labelHandles.Edge.UserData);
        edgeMiddles = vertcat(labelHandles.Edge.Position);
        movedOut = sum((edgeMiddles(:,1:2) - wallStarts(wallNumbers,:)).*outwardNormals(wallNumbers,:),2);
        assert(max(abs(movedOut - growth)) < 1E-9*shapeSize);
        cornerNumbers = vertcat(labelHandles.Vertex.UserData);
        assert(numel(cornerNumbers)==numel(wallNumbers) && all(ismember(cornerNumbers, 1:size(firstPiece.Vertices,1))));
    end
end

% A wrong OutwardSkeleton is an error
errorID = '';
try
    fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, -1, OutwardSkeleton=5, Axes=axesHandle);
catch ME
    errorID = ME.identifier;
end
assert(strcmp(errorID, 'VSkel:plotLabels:badOption'));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% Basic example - NO FIGURE
% This function only draws, so it always draws: with an empty FigNum it
% draws into the axes given
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);
figHandle = figure(figNum); clf(figHandle);
axesHandle = axes(figHandle);

[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 4 0; 4 2; 0 2; 0 0], FigNum=-1);
labelHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0.5, VertexLabels=true, Axes=axesHandle, FigNum=[]);
assert(numel(labelHandles.Vertex)==4);

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figHandle = figure(figNum); clf(figHandle);
axesHandle = axes(figHandle);

[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 4 0; 4 2; 0 2; 0 0], FigNum=-1);
labelHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0.5, VertexLabels=true, Axes=axesHandle, FigNum=-1);
assert(numel(labelHandles.Vertex)==4);

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figHandle = figure(figNum); clf(figHandle);
axesHandle = axes(figHandle);

Niterations = 20;
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 4 0; 4 2; 0 2; 0 0], FigNum=-1);

tic;
for ith_test = 1:Niterations
    labelHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0.5, VertexLabels=true, LabelTracking='inherit', Axes=axesHandle, FigNum=[]);
end
slow_method = toc;

tic;
for ith_test = 1:Niterations
    labelHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0.5, VertexLabels=true, LabelTracking='inherit', Axes=axesHandle, FigNum=-1);
end
fast_method = toc;

% Plot results as bar chart
figure(373737);
clf;
hold on;
barLabels = {'Normal mode','Fast mode (FigNum=-1)'};
X = categorical(barLabels);
X = reordercats(X,barLabels); % Forces bars to appear in this exact order, not alphabetized
Y = [slow_method fast_method]*1000/Niterations;
bar(X,Y)
ylabel('Execution time (Milliseconds)')
fprintf(1,'Average time per call (ms): normal %.3f, fast mode %.3f\n',Y(1),Y(2));


%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

% close all;

%% BUG case: walls on one line but in different places keep their own numbers (B032)
% Failed before the fix (2026-12-15): the along-wall check below stopped
% with an assertion
figNum = 90001;
titleString = sprintf('BUG case: walls on one line but in different places keep their own numbers (B032)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);
axesHandle = axes(figHandle);

% Two 4 x 4 rooms joined by a neck: both rooms' tops lie on y = 4 and both
% bottoms on y = 0. Once the neck closes (cut 0.5), the left room's top
% must keep the left top wall's number, not the smaller number of the
% right room's top on the same line (B032: both got E7). Checked in the
% middle of every depth: (1) the two rooms share no edge number, nor two
% edges of one room (3, below); (2) each
% edge's middle lies beside the original wall its number names, along
% that wall: within the wall's length, plus the cut at each end (corners
% of these right-angled rooms move along a wall by at most the cut)
loops = fcn_VSkel_loadTestShape('two rooms');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
originalPiece = vertexSkeleton(1).polytope(1);
wallStarts = originalPiece.Vertices(originalPiece.Faces(:,1),:);
wallVectors = originalPiece.Vertices(originalPiece.Faces(:,2),:) - wallStarts;
wallLengths = sqrt(sum(wallVectors.^2,2));
wallDirections = wallVectors./wallLengths;
for ith_depth = 1:numel(cut_distance)-1
    middleCut = (cut_distance(ith_depth) + cut_distance(ith_depth+1))/2;
    cla(axesHandle);
    labelHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, middleCut, EdgeLabels=true, ...
        LabelTracking='inherit', Axes=axesHandle);
    edgeIndex = 0;
    roomNumbers = {};
    for ith_piece = 1:numel(vertexSkeleton(ith_depth).polytope)
        thisPiece = vertexSkeleton(ith_depth).polytope(ith_piece);
        movedCorners = thisPiece.Vertices + thisPiece.vector_direction_of_unit_cut*(middleCut - cut_distance(ith_depth));
        pieceNumbers = zeros(0,1);
        for ith_face = 1:size(thisPiece.Faces,1)
            edgeIndex = edgeIndex + 1;
            wallNumber = labelHandles.Edge(edgeIndex).UserData;
            pieceNumbers(end+1,1) = wallNumber; %#ok<SAGROW>
            edgeMiddle = (movedCorners(thisPiece.Faces(ith_face,1),:) + movedCorners(thisPiece.Faces(ith_face,2),:))/2;
            alongWall = dot(edgeMiddle - wallStarts(wallNumber,:), wallDirections(wallNumber,:));
            assert(alongWall >= -middleCut - 1E-9 && alongWall <= wallLengths(wallNumber) + middleCut + 1E-9);
        end
        if size(thisPiece.Vertices,1) > 2   % a room, not the neck's line
            roomNumbers{end+1} = pieceNumbers; %#ok<SAGROW>
            % (3) within a room, no two edges share a number: the two
            % edges on a room's neck side came from two different walls
            % (x = 4 below and above the neck) that only touch end to end
            assert(numel(unique(pieceNumbers))==numel(pieceNumbers));
        end
    end
    if numel(roomNumbers)==2
        assert(isempty(intersect(roomNumbers{1}, roomNumbers{2})));
    end
end

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% Fail conditions
if 1==0

    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 4 0; 4 2; 0 2; 0 0], FigNum=-1);

    %% Fails because corner labels have no Side (they are always outside)
    fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0.5, VertexLabels=struct('Side','inside'));

    %% Fails because Colour is not a text property (Color is)
    fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0.5, EdgeLabels=struct('Colour',[1 0 0]));

    %% Fails because 'renumber' is not a LabelTracking choice
    fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0.5, LabelTracking='renumber');

end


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

%% fcn_INTERNAL_drawShapeAt
function fcn_INTERNAL_drawShapeAt(figHandle, cut_distance, vertexSkeleton, thisCut)
% For the DEMO cases: the original shape (black), the shape at the cut
% (pale blue) and the skeleton's paths (orange), so the labels have
% something to label
axesHandle = axes(figHandle);
hold(axesHandle, 'on');
axis(axesHandle, 'equal');
firstPiece = vertexSkeleton(1).polytope(1);
originalLoops = fcn_VSkel_polytopeLoopsFromFaces(firstPiece.Vertices, firstPiece.Faces, FigNum=-1);
plot(axesHandle, originalLoops{1}(:,1), originalLoops{1}(:,2), 'k-', 'LineWidth', 1.5);
thisDepth = find(cut_distance <= thisCut + 1E-9, 1, 'last');
for ith_piece = 1:numel(vertexSkeleton(thisDepth).polytope)
    thisPiece = vertexSkeleton(thisDepth).polytope(ith_piece);
    movedCorners = thisPiece.Vertices + thisPiece.vector_direction_of_unit_cut*(thisCut - cut_distance(thisDepth));
    movedLoops = fcn_VSkel_polytopeLoopsFromFaces(movedCorners, thisPiece.Faces, FigNum=-1);
    for ith_loop = 1:numel(movedLoops)
        plot(axesHandle, movedLoops{ith_loop}(:,1), movedLoops{ith_loop}(:,2), '-', 'Color', [0 0.25 0.6], 'LineWidth', 1.5);
    end
end
for ith_depth = 1:numel(cut_distance)-1
    for ith_piece = 1:numel(vertexSkeleton(ith_depth).polytope)
        thisPiece = vertexSkeleton(ith_depth).polytope(ith_piece);
        pathEnds = thisPiece.Vertices + thisPiece.vector_direction_of_unit_cut*(cut_distance(ith_depth+1) - cut_distance(ith_depth));
        for ith_corner = 1:size(thisPiece.Vertices,1)
            plot(axesHandle, [thisPiece.Vertices(ith_corner,1) pathEnds(ith_corner,1)], ...
                [thisPiece.Vertices(ith_corner,2) pathEnds(ith_corner,2)], '-', 'Color', [0.9 0.4 0.1]);
        end
    end
end
end % Ends fcn_INTERNAL_drawShapeAt
