% script_test_fcn_VSkel_fieldBuild.m
% tests fcn_VSkel_fieldBuild.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write, card #1 (fields of shapes) plan step 1, W035
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - checks the field Outward in place of FirstOutwardCut (Q189 A)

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

%% DEMO case: A field of three shapes, named
figNum = 10001;
titleString = sprintf('DEMO case: A field of three shapes, named');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Three separate shapes, each a closed loop of xy points (first point
% repeated at the end): a small square, a larger square, and an L
loopsList = {[0 0; 2 0; 2 2; 0 2; 0 0], ...
    [4 0; 8 0; 8 4; 4 4; 4 0], ...
    [10 0; 14 0; 14 1.5; 11.5 1.5; 11.5 4; 10 4; 10 0]};

% The call, exactly as you would type it:
%   loopsList - one shape per member
%   Names     - a name for each member
%   FigNum    - the figure to plot the field in
field = fcn_VSkel_fieldBuild(loopsList, Names={'small square','large square','L'}, FigNum=figNum);

% For automatic testing only: check the results
% Check variable types and sizes
assert(isstruct(field));
assert(isequal(size(field), [3 1]));
assert(all(isfield(field, {'Name','Loops','Cuts','Skeleton','Stored','FinalCut','Outward','Seed'})));

% Check variable values: the names, and the final cuts (half the side of
% each square)
assert(strcmp(field(1).Name, 'small square'));
assert(strcmp(field(3).Name, 'L'));
assert(abs(field(1).FinalCut - 1) < 1E-10);
assert(abs(field(2).FinalCut - 2) < 1E-10);

% Make sure plot opened up: find this case's figure by its number (never
% gcf: in hidden runs MATLAB can make an earlier figure current)
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(figHandle));
assert(~isempty(findobj(figHandle,'Type','axes')));
assert(~isempty(findobj(figHandle,'Type','polygon')));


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

%% TEST case: A square's seed is its centre point
figNum = 20001;
titleString = sprintf('TEST case: A square''s seed is its centre point');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The square from (0,0) to (2,2) shrinks to the point (1,1) at cut 1
field = fcn_VSkel_fieldBuild({[0 0; 2 0; 2 2; 0 2; 0 0]});
assert(abs(field.FinalCut - 1) < 1E-10);
assert(isequal(size(field.Seed), [2 2]));
assert(max(abs(field.Seed(1,:) - [1 1])) < 1E-10);
assert(all(isnan(field.Seed(2,:))));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Default names, and the stored skeleton matches the skeleton
figNum = 20002;
titleString = sprintf('TEST case: Default names, and the stored skeleton matches the skeleton');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

loopsList = {[0 0; 2 0; 2 2; 0 2; 0 0], [0 0; 4 0; 4 1; 0 1; 0 0]};
field = fcn_VSkel_fieldBuild(loopsList);
assert(strcmp(field(1).Name, 'member 1'));
assert(strcmp(field(2).Name, 'member 2'));
for ith_member = 1:2
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loopsList{ith_member}, FigNum=-1);
    assert(isequal(field(ith_member).Cuts, cut_distance));
    % (isequaln: the stored outlines have NaN rows between loops)
    assert(isequaln(field(ith_member).Stored, fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=-1)));
    assert(isequal(field(ith_member).Loops, loopsList{ith_member}));
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A member given as a cell array of loops, with a hole
figNum = 20003;
titleString = sprintf('TEST case: A member given as a cell array of loops, with a hole');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A 10 x 5 rectangle with a clockwise hole, and the same outline as a
% plain matrix: both forms are taken
withHole = {[0 0; 10 0; 10 5; 0 5; 0 0], [4 1; 4 4; 6 4; 6 1; 4 1]};
field = fcn_VSkel_fieldBuild({withHole, withHole{1}});
assert(numel(field)==2);
assert(field(1).FinalCut > 0);
% The hole makes the shape thinner, so it is gone sooner
assert(field(1).FinalCut < field(2).FinalCut);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The first outward cut: none for a square, -0.5 for a notch
figNum = 20004;
titleString = sprintf('TEST case: The first outward cut: none for a square, -0.5 for a notch');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The notch's bottom wall, 1 long between two inward corners, shrinks
% from both ends as the shape grows outward: it is gone at a cut of -0.5
notchShape = [0 0; 5 0; 5 3; 3 3; 3 1; 2 1; 2 3; 0 3; 0 0];
field = fcn_VSkel_fieldBuild({[0 0; 2 0; 2 2; 0 2; 0 0], notchShape});
assert(isequal(field(1).Outward.Cuts, 0)); % a convex shape has no event as it grows
assert(abs(field(2).Outward.Cuts(2) - 0.5) < 1E-10); % its notch closes at a growth of 0.5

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

field = fcn_VSkel_fieldBuild({[0 0; 2 0; 2 2; 0 2; 0 0]}, FigNum=[]);
assert(abs(field.FinalCut - 1) < 1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Fast mode gives the same result as normal mode
loopsList = {[0 0; 2 0; 2 2; 0 2; 0 0], [0 0; 4 0; 4 1.5; 1.5 1.5; 1.5 4; 0 4; 0 0]};
fieldNormal = fcn_VSkel_fieldBuild(loopsList, FigNum=[]);
fieldFast = fcn_VSkel_fieldBuild(loopsList, FigNum=-1);
assert(isequaln(fieldNormal, fieldFast));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 10;
loopsList = {[0 0; 2 0; 2 2; 0 2; 0 0], [0 0; 4 0; 4 1.5; 1.5 1.5; 1.5 4; 0 4; 0 0]};

tic;
for ith_test = 1:Niterations
    field = fcn_VSkel_fieldBuild(loopsList, FigNum=[]);
end
slow_method = toc;

tic;
for ith_test = 1:Niterations
    field = fcn_VSkel_fieldBuild(loopsList, FigNum=-1);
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

    %% Fails because loopsList is not a cell array
    fcn_VSkel_fieldBuild([0 0; 2 0; 2 2; 0 2; 0 0]);

    %% Fails because a member is not a matrix of xy points
    fcn_VSkel_fieldBuild({[0 0; 2 0; 2 2; 0 2; 0 0], 'square'});

    %% Fails because there are fewer names than members
    fcn_VSkel_fieldBuild({[0 0; 2 0; 2 2; 0 2; 0 0], [4 0; 6 0; 6 2; 4 2; 4 0]}, Names={'only one'});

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

% (none)
