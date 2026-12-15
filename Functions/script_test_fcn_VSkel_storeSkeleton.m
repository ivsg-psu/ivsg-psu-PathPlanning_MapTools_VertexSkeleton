% script_test_fcn_VSkel_storeSkeleton.m
% tests fcn_VSkel_storeSkeleton.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write, moved out of demo 8 (script_demo_VSkel_methods), VertexSkeleton W032, Q102 A

% TO-DO:
%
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

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: Store the skeleton of a floor plan
figNum = 10001;
titleString = sprintf('DEMO case: Store the skeleton of a floor plan');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A test shape (a cell array of loops), and its vertex skeleton
loops = fcn_VSkel_loadTestShape('showcase floor plan');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);

% The call, exactly as you would type it:
%   cut_distance   - the cut at which each depth of the skeleton starts
%   vertexSkeleton - the skeleton, one entry per depth
%   FigNum         - the figure to plot the outline of each stretch's start in
storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=figNum);

% For automatic testing only: check the results
% Check variable types and sizes
assert(isstruct(storedSkeleton));
assert(all(isfield(storedSkeleton, {'Cuts','Base','Direction'})));
assert(iscell(storedSkeleton.Base));
assert(numel(storedSkeleton.Base)==numel(cut_distance));

% Check variable values
assert(isequal(storedSkeleton.Cuts, cut_distance));

% Make sure plot opened up: find this case's figure by its number (never
% gcf: in hidden runs MATLAB can make an earlier figure current)
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(figHandle));
assert(~isempty(findobj(figHandle,'Type','axes')));
assert(~isempty(findobj(figHandle,'Type','line')));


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

%% TEST case: A square, worked by hand
figNum = 20001;
titleString = sprintf('TEST case: A square, worked by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The square from (0,0) to (2,2) shrinks to its middle, (1,1), at cut 1.
% Each corner moves straight toward the middle, so its direction for a
% cut of 1 is (1,1) minus the corner.
[cut_distance, vertexSkeleton, squareCorners] = fcn_INTERNAL_squareSkeleton;
storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton);
assert(isequal(storedSkeleton.Cuts, cut_distance));
assert(abs(cut_distance(end) - 1) < 1E-10);

% Depth 1: one closed loop of the 4 corners (the first repeated at the
% end, as fcn_VSkel_polytopeLoopsFromFaces gives it), then a NaN row
base = storedSkeleton.Base{1};
direction = storedSkeleton.Direction{1};
assert(isequal(size(base), [6 2]));
assert(all(isnan(base(6,:))));
assert(isequal(direction(6,:), [0 0]));
assert(isequal(base(1,:), base(5,:)));
assert(max(max(abs(sortrows(base(1:4,:)) - sortrows(squareCorners)))) < 1E-10);
assert(max(max(abs(direction(1:5,:) - ([1 1] - base(1:5,:))))) < 1E-10);
% The loop is in the order of the skeleton's faces: counter-clockwise
assert(fcn_INTERNAL_signedArea(base(1:5,:)) > 0);

% The last depth: the square has become a point, which has no outline
assert(isempty(storedSkeleton.Base{end}));
assert(isempty(storedSkeleton.Direction{end}));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Base and Direction match, row for row, on several shapes
figNum = 20002;
titleString = sprintf('TEST case: Base and Direction match, row for row, on several shapes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% On each shape: one entry per depth in Base and Direction, the same size,
% and NaN rows in Base exactly where Direction has its 0 0 separator rows
shapeNames = {'showcase floor plan', 'two rooms', 'L, unequal widths', 'single bush'};
for ith_shape = 1:numel(shapeNames)
    loops = fcn_VSkel_loadTestShape(shapeNames{ith_shape});
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
    storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton);
    assert(isequal(storedSkeleton.Cuts, cut_distance));
    assert(numel(storedSkeleton.Base)==numel(cut_distance));
    assert(numel(storedSkeleton.Direction)==numel(cut_distance));
    for ith_depth = 1:numel(cut_distance)
        base = storedSkeleton.Base{ith_depth};
        direction = storedSkeleton.Direction{ith_depth};
        assert(isequal(size(base), size(direction)));
        assert(size(base,2)==2);
        flagNaN = any(isnan(base),2);
        assert(isequal(flagNaN, all(isnan(base),2)));         % a NaN row is NaN in both columns
        assert(all(all(direction(flagNaN,:)==0)));            % 0 0 beside every NaN row
        assert(~any(isnan(direction(:))));                    % no NaN in Direction
        if ~isempty(base)
            assert(flagNaN(end));                             % every loop ends with a NaN row
        end
    end
    % The first depth holds the whole shape: not empty
    assert(~isempty(storedSkeleton.Base{1}));
end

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

[cut_distance, vertexSkeleton] = fcn_INTERNAL_squareSkeleton;
storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=[]);
assert(isequal(size(storedSkeleton.Base{1}), [6 2]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Fast mode gives the same result as normal mode
loops = fcn_VSkel_loadTestShape('showcase floor plan');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
storedNormal = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=[]);
storedFast = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
assert(isequaln(storedNormal, storedFast));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 20;
loops = fcn_VSkel_loadTestShape('showcase floor plan');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);

tic;
for ith_test = 1:Niterations
    storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=[]);
end
slow_method = toc;

tic;
for ith_test = 1:Niterations
    storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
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

    %% Fails because vertexSkeleton has a different number of depths than cut_distance
    [cut_distance, vertexSkeleton] = fcn_INTERNAL_squareSkeleton;
    fcn_VSkel_storeSkeleton([cut_distance; 2], vertexSkeleton);

    %% Fails because cut_distance is a row, not a column
    [cut_distance, vertexSkeleton] = fcn_INTERNAL_squareSkeleton;
    fcn_VSkel_storeSkeleton(cut_distance', vertexSkeleton);

end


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

%% fcn_INTERNAL_squareSkeleton
function [cut_distance, vertexSkeleton, squareCorners] = fcn_INTERNAL_squareSkeleton
% The vertex skeleton of the square from (0,0) to (2,2), and its 4 corners
squareCorners = [0 0; 2 0; 2 2; 0 2];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton({[squareCorners; squareCorners(1,:)]}, FigNum=-1);
end % Ends fcn_INTERNAL_squareSkeleton

%% fcn_INTERNAL_signedArea
function loopArea = fcn_INTERNAL_signedArea(thisLoop)
% A closed loop's area (shoelace formula): plus when counter-clockwise,
% minus when clockwise
loopArea = 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
end % Ends fcn_INTERNAL_signedArea
