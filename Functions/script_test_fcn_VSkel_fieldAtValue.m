% script_test_fcn_VSkel_fieldAtValue.m
% tests fcn_VSkel_fieldAtValue.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write, card #1 (fields of shapes) plan step 1, W035; the code
%   % tests of section 6 of Documents/Documentation_VertexSkeleton_fields.md
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the outward cap (Q174 A) and Contact 'merge', 'mergeSkeleton', 'stop'
%   % (cases 20009-20011), card #1 plan step 3

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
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

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: A field cut by one amount: the thin members vanish first
figNum = 10001;
titleString = sprintf('DEMO case: A field cut by one amount: the thin members vanish first');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A field of three shapes: a small square, a large square, an L
loopsList = {[0 0; 2 0; 2 2; 0 2; 0 0], ...
    [4 0; 8 0; 8 4; 4 4; 4 0], ...
    [10 0; 14 0; 14 1.5; 11.5 1.5; 11.5 4; 10 4; 10 0]};
field = fcn_VSkel_fieldBuild(loopsList, FigNum=-1);

% How far every wall of every member moves inward
thisValue = 0.6;

% The call, exactly as you would type it:
%   field     - the field, from fcn_VSkel_fieldBuild
%   thisValue - the common cut, since Alignment is 'cut'
%   Alignment - 'cut': every member is cut by the same amount
%   FigNum    - the figure to plot the field in
[outlines, cuts, expansions] = fcn_VSkel_fieldAtValue(field, thisValue, Alignment='cut', FigNum=figNum);

% For automatic testing only: check the results
% Check variable types and sizes
assert(iscell(outlines) && isequal(size(outlines), [3 1]));
assert(isequal(size(cuts), [3 1]));
assert(isequal(size(expansions), [3 1]));

% Check variable values: every member is cut by 0.6, and its expansion
% counts from its own final cut
assert(all(abs(cuts - 0.6) < 1E-12));
assert(all(abs(expansions - ([field.FinalCut]' - 0.6)) < 1E-12));

% Make sure plot opened up: find this case's figure by its number (never
% gcf: in hidden runs MATLAB can make an earlier figure current)
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(figHandle));
assert(~isempty(findobj(figHandle,'Type','axes')));
assert(~isempty(findobj(figHandle,'Type','polygon')));

%% DEMO case: A field grown from its seeds by one amount
figNum = 10002;
titleString = sprintf('DEMO case: A field grown from its seeds by one amount');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The same field of three shapes
loopsList = {[0 0; 2 0; 2 2; 0 2; 0 0], ...
    [4 0; 8 0; 8 4; 4 4; 4 0], ...
    [10 0; 14 0; 14 1.5; 11.5 1.5; 11.5 4; 10 4; 10 0]};
field = fcn_VSkel_fieldBuild(loopsList, FigNum=-1);

% How far every member has grown from its seed
thisValue = 0.8;

% The call, exactly as you would type it:
%   field     - the field, from fcn_VSkel_fieldBuild
%   thisValue - the common expansion, since Alignment is 'expansion'
%   Alignment - 'expansion': every member grows from its seed by the same amount
%   FigNum    - the figure to plot the field in
[outlines, cuts, expansions] = fcn_VSkel_fieldAtValue(field, thisValue, Alignment='expansion', FigNum=figNum);

% For automatic testing only: check the results
% Check variable values: every member has grown by 0.8, so each is drawn
% at its own cut, its final cut minus 0.8
assert(all(abs(expansions - 0.8) < 1E-12));
assert(all(abs(cuts - ([field.FinalCut]' - 0.8)) < 1E-12));

% Make sure plot opened up
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(figHandle));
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

%% TEST case: One member, 'cut': the outline equals fcn_VSkel_shapeAtCut
figNum = 20001;
titleString = sprintf('TEST case: One member, ''cut'': the outline equals fcn_VSkel_shapeAtCut');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

loops = fcn_VSkel_loadTestShape('showcase floor plan');
field = fcn_VSkel_fieldBuild({loops}, FigNum=-1);
for thisCut = [0 0.1 0.3 0.6 0.9]*field.FinalCut
    outlines = fcn_VSkel_fieldAtValue(field, thisCut);
    assert(isequaln(outlines{1}, fcn_VSkel_shapeAtCut(field.Stored, thisCut)));
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: 'expansion': the original at e = its final cut, the seed at e = 0
figNum = 20002;
titleString = sprintf('TEST case: ''expansion'': the original at e = its final cut, the seed at e = 0');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

loopsList = {[0 0; 2 0; 2 2; 0 2; 0 0], [4 0; 8 0; 8 4; 4 4; 4 0], [10 0; 14 0; 14 1; 10 1; 10 0]};
field = fcn_VSkel_fieldBuild(loopsList, FigNum=-1);
for ith_member = 1:numel(field)
    % At e = its final cut, the member is drawn at cut 0: its original
    outlines = fcn_VSkel_fieldAtValue(field, field(ith_member).FinalCut, Alignment='expansion');
    assert(max(max(abs(outlines{ith_member} - field(ith_member).Stored.Base{1}), [], 'omitnan')) < 1E-10);
    assert(abs(fcn_INTERNAL_outlineArea(outlines{ith_member}) - fcn_INTERNAL_outlineArea(field(ith_member).Stored.Base{1})) < 1E-10);
end
% At e = 0, every member is its seed (zero area), even with ShowLeftovers
% false (the default)
[outlines, cuts] = fcn_VSkel_fieldAtValue(field, 0, Alignment='expansion');
for ith_member = 1:numel(field)
    assert(isequaln(outlines{ith_member}, field(ith_member).Seed));
    assert(fcn_INTERNAL_outlineArea(outlines{ith_member}) == 0);
    assert(abs(cuts(ith_member) - field(ith_member).FinalCut) < 1E-12);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Two members, 'cut': the thin one is gone past its final cut
figNum = 20003;
titleString = sprintf('TEST case: Two members, ''cut'': the thin one is gone past its final cut');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A 2 x 2 square (gone at cut 1) and a 4 x 4 square (gone at cut 2)
field = fcn_VSkel_fieldBuild({[0 0; 2 0; 2 2; 0 2; 0 0], [4 0; 8 0; 8 4; 4 4; 4 0]}, FigNum=-1);
[outlines, ~, expansions] = fcn_VSkel_fieldAtValue(field, 1.5);
assert(isempty(outlines{1}) && size(outlines{1},2)==2);
% The large square at cut 1.5 is 1 x 1
assert(abs(fcn_INTERNAL_outlineArea(outlines{2}) - 1) < 1E-10);
% The thin one's expansion is negative: it was cut past its final cut
assert(abs(expansions(1) - (-0.5)) < 1E-12);
assert(abs(expansions(2) - 0.5) < 1E-12);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Members grown into each other: the touching list, and both drawn whole
figNum = 20004;
titleString = sprintf('TEST case: Members grown into each other: the touching list, and both drawn whole');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Two 2 x 2 squares 1 apart, and a third far away. Grown outward by 0.4
% they are apart; by 0.5 their walls meet at x = 2.5; by 0.6 they overlap.
loopsList = {[0 0; 2 0; 2 2; 0 2; 0 0], [3 0; 5 0; 5 2; 3 2; 3 0], [20 0; 22 0; 22 2; 20 2; 20 0]};
field = fcn_VSkel_fieldBuild(loopsList, FigNum=-1);
[~, ~, ~, touching] = fcn_VSkel_fieldAtValue(field, -0.4);
assert(isempty(touching) && size(touching,2)==2);
[~, ~, ~, touching] = fcn_VSkel_fieldAtValue(field, -0.5);
assert(isequal(touching, [1 2]));
[outlines, ~, ~, touching] = fcn_VSkel_fieldAtValue(field, -0.6);
assert(isequal(touching, [1 2]));
% 'overlap': each is drawn whole, a 3.2 x 3.2 square
assert(abs(fcn_INTERNAL_outlineArea(outlines{1}) - 3.2^2) < 1E-10);
assert(abs(fcn_INTERNAL_outlineArea(outlines{2}) - 3.2^2) < 1E-10);
% Squares that only share a corner touch too
field = fcn_VSkel_fieldBuild({[0 0; 2 0; 2 2; 0 2; 0 0], [3 3; 5 3; 5 5; 3 5; 3 3]}, FigNum=-1);
[~, ~, ~, touching] = fcn_VSkel_fieldAtValue(field, -0.5);
assert(isequal(touching, [1 2]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: One expansion-zero cut for all: e = Z - c
figNum = 20005;
titleString = sprintf('TEST case: One expansion-zero cut for all: e = Z - c');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

field = fcn_VSkel_fieldBuild({[0 0; 2 0; 2 2; 0 2; 0 0], [4 0; 8 0; 8 4; 4 4; 4 0]}, FigNum=-1);
% 'cut': every member at c = 0.5, e = 3 - 0.5
[~, cuts, expansions] = fcn_VSkel_fieldAtValue(field, 0.5, ExpansionZeroCut=3);
assert(all(abs(cuts - 0.5) < 1E-12));
assert(all(abs(expansions - 2.5) < 1E-12));
% 'expansion': every member at e = 2.5, so c = 3 - 2.5
[outlines, cuts, expansions] = fcn_VSkel_fieldAtValue(field, 2.5, Alignment='expansion', ExpansionZeroCut=3);
assert(all(abs(cuts - 0.5) < 1E-12));
assert(all(abs(expansions - 2.5) < 1E-12));
assert(abs(fcn_INTERNAL_outlineArea(outlines{1}) - 1) < 1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Grown past the first outward event: one warning per member
figNum = 20006;
titleString = sprintf('TEST case: Grown past the first outward event: one warning per member');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Two notched shapes (first outward event at cut -0.5) and a square (none)
notchShape = [0 0; 5 0; 5 3; 3 3; 3 1; 2 1; 2 3; 0 3; 0 0];
field = fcn_VSkel_fieldBuild({notchShape, notchShape + [10 0], [20 0; 22 0; 22 2; 20 2; 20 0]}, FigNum=-1);
% Before the event: no warning
warningText = evalc('fcn_VSkel_fieldAtValue(field, -0.4);');
assert(~contains(warningText, 'first outward event'));
% Past it: one warning for each notched member, none for the square
lastwarn('');
warningText = evalc('fcn_VSkel_fieldAtValue(field, -0.7);');
assert(numel(strfind(warningText, 'first outward event')) == 2);
assert(contains(warningText, 'Member 1') && contains(warningText, 'Member 2') && ~contains(warningText, 'Member 3'));
[~, warningID] = lastwarn;
assert(strcmp(warningID, 'VSkel:fieldAtValue:pastFirstOutwardEvent'));
% The notched members stop growing at their event (Q174 A): drawn at cut
% -0.5, the same as asking for -0.5; the square grows on to -0.7
warningState = warning('off','VSkel:fieldAtValue:pastFirstOutwardEvent');
[outlinesPast, cutsPast] = fcn_VSkel_fieldAtValue(field, -0.7);
warning(warningState);
outlinesAtEvent = fcn_VSkel_fieldAtValue(field, -0.5);
assert(max(max(abs(outlinesPast{1} - outlinesAtEvent{1}), [], 'omitnan')) < 1E-12);
assert(abs(cutsPast(1) - (-0.5)) < 1E-12 && abs(cutsPast(2) - (-0.5)) < 1E-12);
assert(abs(cutsPast(3) - (-0.7)) < 1E-12);
assert(abs(fcn_INTERNAL_outlineArea(outlinesPast{3}) - 3.4^2) < 1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: ShowLeftovers gives the seed past the final cut
figNum = 20007;
titleString = sprintf('TEST case: ShowLeftovers gives the seed past the final cut');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

field = fcn_VSkel_fieldBuild({[0 0; 2 0; 2 2; 0 2; 0 0]}, FigNum=-1);
for thisCut = [1 1.5]
    outlines = fcn_VSkel_fieldAtValue(field, thisCut);
    assert(isempty(outlines{1}));
    outlines = fcn_VSkel_fieldAtValue(field, thisCut, ShowLeftovers=true);
    assert(isequaln(outlines{1}, field.Seed));
end
% 'expansion' past the seed (e below 0): gone unless ShowLeftovers
outlines = fcn_VSkel_fieldAtValue(field, -0.5, Alignment='expansion');
assert(isempty(outlines{1}));
outlines = fcn_VSkel_fieldAtValue(field, -0.5, Alignment='expansion', ShowLeftovers=true);
assert(isequaln(outlines{1}, field.Seed));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: 'expansion' past the original grows it outward
figNum = 20008;
titleString = sprintf('TEST case: ''expansion'' past the original grows it outward');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The 2 x 2 square (final cut 1) grown by e = 1.5 is drawn at cut -0.5:
% the square from -0.5 to 2.5, of area 3 x 3
field = fcn_VSkel_fieldBuild({[0 0; 2 0; 2 2; 0 2; 0 0]}, FigNum=-1);
[outlines, cuts] = fcn_VSkel_fieldAtValue(field, 1.5, Alignment='expansion');
assert(abs(cuts - (-0.5)) < 1E-12);
assert(abs(fcn_INTERNAL_outlineArea(outlines{1}) - 9) < 1E-10);
grownPoints = outlines{1}(~isnan(outlines{1}(:,1)),:);
assert(max(abs([min(grownPoints) max(grownPoints)] - [-0.5 -0.5 2.5 2.5])) < 1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Contact 'merge': touching members drawn as one union
figNum = 20009;
titleString = sprintf('TEST case: Contact ''merge'': touching members drawn as one union');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Two 2 x 2 squares 1 apart and a third far away, grown outward by 0.6:
% the first two overlap, and their union is 6.2 x 3.2
loopsList = {[0 0; 2 0; 2 2; 0 2; 0 0], [3 0; 5 0; 5 2; 3 2; 3 0], [20 0; 22 0; 22 2; 20 2; 20 0]};
field = fcn_VSkel_fieldBuild(loopsList, FigNum=-1);
[outlines, cuts, ~, touching, groups] = fcn_VSkel_fieldAtValue(field, -0.6, Contact='merge');
assert(isequal(touching, [1 2]));
assert(isequal(groups, {[1 2]; 3}));
assert(isequaln(outlines{1}, outlines{2}));
assert(abs(fcn_INTERNAL_outlineArea(outlines{1}) - 6.2*3.2) < 1E-9);
assert(abs(fcn_INTERNAL_outlineArea(outlines{3}) - 3.2^2) < 1E-10);
assert(all(abs(cuts - (-0.6)) < 1E-12));
% Apart (grown by 0.4), nothing is merged
[outlines, ~, ~, touching, groups] = fcn_VSkel_fieldAtValue(field, -0.4, Contact='merge');
assert(isempty(touching));
assert(isequal(groups, {1; 2; 3}));
assert(abs(fcn_INTERNAL_outlineArea(outlines{1}) - 2.8^2) < 1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Contact 'stop': the whole field stops at the first touch
figNum = 20010;
titleString = sprintf('TEST case: Contact ''stop'': the whole field stops at the first touch');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The same three squares: the first two touch when grown by 0.5, so asked
% for 0.6 every member, the far one too, stops at 0.5 (Q167)
loopsList = {[0 0; 2 0; 2 2; 0 2; 0 0], [3 0; 5 0; 5 2; 3 2; 3 0], [20 0; 22 0; 22 2; 20 2; 20 0]};
field = fcn_VSkel_fieldBuild(loopsList, FigNum=-1);
% (The first touch is found within the touching tolerance, 1E-9 of the
% field's size, about 2E-8 here: hence the 1E-7 below)
[outlines, cuts, expansions, touching] = fcn_VSkel_fieldAtValue(field, -0.6, Contact='stop');
assert(all(abs(cuts - (-0.5)) < 1E-7));
assert(all(abs(expansions - ([field.FinalCut]' + 0.5)) < 1E-7));
assert(isequal(touching, [1 2]));
assert(abs(fcn_INTERNAL_outlineArea(outlines{3}) - 3^2) < 1E-6);
% The same in 'expansion': the squares (final cut 1) touch at e = 1.5
[~, cuts, expansions] = fcn_VSkel_fieldAtValue(field, 2, Alignment='expansion', Contact='stop');
assert(all(abs(expansions - 1.5) < 1E-7));
assert(all(abs(cuts - (-0.5)) < 1E-7));
% Before any touch, 'stop' changes nothing
[~, cuts] = fcn_VSkel_fieldAtValue(field, -0.3, Contact='stop');
assert(all(abs(cuts - (-0.3)) < 1E-12));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Contact 'mergeSkeleton': the joined shape grows on its own skeleton
figNum = 20011;
titleString = sprintf('TEST case: Contact ''mergeSkeleton'': the joined shape grows on its own skeleton');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The two squares join at a growth of 0.5 into a 6 x 3 rectangle, which
% then grows by 0.1 more: 6.2 x 3.2, worked by hand
loopsList = {[0 0; 2 0; 2 2; 0 2; 0 0], [3 0; 5 0; 5 2; 3 2; 3 0], [20 0; 22 0; 22 2; 20 2; 20 0]};
field = fcn_VSkel_fieldBuild(loopsList, FigNum=-1);
[outlines, cuts, ~, ~, groups] = fcn_VSkel_fieldAtValue(field, -0.6, Contact='mergeSkeleton');
assert(isequal(groups, {[1 2]; 3}));
assert(isequaln(outlines{1}, outlines{2}));
% One loop (the joined rectangle), not two squares
assert(sum(isnan(outlines{1}(:,1))) == 1);
assert(abs(fcn_INTERNAL_outlineArea(outlines{1}) - 6.2*3.2) < 1E-6);
assert(all(abs(cuts - (-0.6)) < 1E-7));
% Squares that touch only at a corner: either skeletonized or drawn merged
% with a warning, but never an error
field = fcn_VSkel_fieldBuild({[0 0; 2 0; 2 2; 0 2; 0 0], [3 3; 5 3; 5 5; 3 5; 3 3]}, FigNum=-1);
warningState = warning('off','VSkel:fieldAtValue:mergeSkeletonFailed');
outlines = fcn_VSkel_fieldAtValue(field, -0.6, Contact='mergeSkeleton');
warning(warningState);
assert(fcn_INTERNAL_outlineArea(outlines{1}) > 2*3.2^2 - 1);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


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
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);
figure(figNum); close(figNum);

field = fcn_VSkel_fieldBuild({[0 0; 2 0; 2 2; 0 2; 0 0]}, FigNum=-1);
outlines = fcn_VSkel_fieldAtValue(field, 0.5, FigNum=[]);
assert(abs(fcn_INTERNAL_outlineArea(outlines{1}) - 1) < 1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Fast mode gives the same result as normal mode
loopsList = {[0 0; 2 0; 2 2; 0 2; 0 0], [4 0; 8 0; 8 4; 4 4; 4 0]};
field = fcn_VSkel_fieldBuild(loopsList, FigNum=-1);
for alignmentOption = {'cut','expansion'}
    [outlinesNormal, cutsNormal, expansionsNormal, touchingNormal] = fcn_VSkel_fieldAtValue(field, 0.7, Alignment=alignmentOption{1}, FigNum=[]);
    [outlinesFast, cutsFast, expansionsFast, touchingFast] = fcn_VSkel_fieldAtValue(field, 0.7, Alignment=alignmentOption{1}, FigNum=-1);
    assert(isequaln(outlinesNormal, outlinesFast));
    assert(isequal(cutsNormal, cutsFast) && isequal(expansionsNormal, expansionsFast));
    assert(isequal(touchingNormal, touchingFast));
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 200;
loopsList = {[0 0; 2 0; 2 2; 0 2; 0 0], [4 0; 8 0; 8 4; 4 4; 4 0], fcn_VSkel_loadTestShape('showcase floor plan')};
field = fcn_VSkel_fieldBuild(loopsList, FigNum=-1);

tic;
for ith_test = 1:Niterations
    outlines = fcn_VSkel_fieldAtValue(field, 0.5, FigNum=[]);
end
slow_method = toc;

tic;
for ith_test = 1:Niterations
    outlines = fcn_VSkel_fieldAtValue(field, 0.5, FigNum=-1);
end
fast_method = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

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

%% BUG
% (none yet)

%% Fail conditions
if 1==0

    %% Fails because the field is not one from fcn_VSkel_fieldBuild
    fcn_VSkel_fieldAtValue(struct('Cuts', 0), 0.5);

    %% Fails because the value is not one number
    field = fcn_VSkel_fieldBuild({[0 0; 2 0; 2 2; 0 2; 0 0]});
    fcn_VSkel_fieldAtValue(field, [0.1 0.2]);

    %% Fails because the alignment is not 'cut' or 'expansion'
    field = fcn_VSkel_fieldBuild({[0 0; 2 0; 2 2; 0 2; 0 0]});
    fcn_VSkel_fieldAtValue(field, 0.5, Alignment='grow');

    %% Fails because the contact option is not a known word
    field = fcn_VSkel_fieldBuild({[0 0; 2 0; 2 2; 0 2; 0 0]});
    fcn_VSkel_fieldAtValue(field, 0.5, Contact='bounce');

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

%% fcn_INTERNAL_outlineArea
function totalArea = fcn_INTERNAL_outlineArea(outlinePoints)
% The area inside the loops of an outline (NaN rows between loops): the
% signed areas of all its loops added up (outer loops counter-clockwise
% count plus, holes clockwise count minus); 0 for points and segments
totalArea = 0;
loopBreaks = [0; find(isnan(outlinePoints(:,1))); size(outlinePoints,1)+1];
for ith_loop = 1:numel(loopBreaks)-1
    thisLoop = outlinePoints(loopBreaks(ith_loop)+1:loopBreaks(ith_loop+1)-1, :);
    if size(thisLoop,1) >= 4
        totalArea = totalArea + 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
    end
end
end % Ends fcn_INTERNAL_outlineArea
