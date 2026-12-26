function storedGrowth = fcn_VSkel_openSpaceSkeleton(loops, options)
% fcn_VSkel_openSpaceSkeleton
% How a shape grows outward, found from the vertex skeleton of the open
% space around it (Sean, 2026-12-26). Put the shape in a large box: the
% shape grows exactly as the space between it and the box shrinks. So the
% skeleton of that space gives the grown shape for any amount, also past
% the point where a wall of the shape vanishes, where two parts of its
% outline meet, or where a gap closes off a pocket (which then shrinks away
% on its own). A hole of the shape is open space too: it shrinks as the
% shape around it grows. After its last event the shape keeps its corners
% for good, and only gets larger.
%
% The result is stored like a skeleton from fcn_VSkel_storeSkeleton, with
% the growth in place of the cut, so the shape grown by g is
%        outlinePoints = fcn_VSkel_shapeAtCut(storedGrowth, g)
% for g from 0 to storedGrowth.GrowthLimit.
%
% FORMAT:
%
%       storedGrowth = fcn_VSkel_openSpaceSkeleton(loops, (MaxGrowth=maxGrowth), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      input.
%
% INPUTS:
%
%      loops: the shape, in a form fcn_VSkel_polytopeFindVertexSkeleton
%      takes: an (m+1)-by-2 matrix of xy points with its first point
%      repeated at the end, or a cell array of such loops (outer loops
%      counter-clockwise, holes clockwise).
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      MaxGrowth: how far the shape must be able to grow, one number above
%      0. The box is made large enough for it. If empty (the default), the
%      size of the shape (its larger side).
%
%      FigNum: a figure number to plot the shape, and its outline after
%      each event, in. If empty (the default), no plot is made. If set to
%      -1, skips debugging, makes no plot, and runs as fast as it can.
%
% OUTPUTS:
%
%      storedGrowth: a structure with the fields
%         Cuts: an M-by-1 array, the growth at which each stretch starts
%            (0, then every event)
%         Base, Direction: 1-by-M cell arrays, as fcn_VSkel_storeSkeleton
%            gives them: the outline at the start of each stretch, each
%            loop closed and followed by a NaN row, and beside each point
%            its direction of travel for a growth of 1. Outer loops run
%            counter-clockwise; holes and closed pockets clockwise
%         GrowthLimit: the largest growth the result is good for (where the
%            box would be reached), MaxGrowth or more
%
% DEPENDENCIES:
%
%      fcn_VSkel_polytopeCleanLoops
%      fcn_VSkel_polytopeFindVertexSkeleton
%      fcn_VSkel_storeSkeleton
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_VSkel_openSpaceSkeleton for a full test suite.
%
% This function was written on 2026_12_26 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write, Sean's open-space idea (VertexSkeleton Q189 A, W035); study
%   % Documents/Documentation_VertexSkeleton_research_openSpace.md

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - 2D only, as the rest of the library


% Declare the inputs. The loops are checked by fcn_VSkel_polytopeCleanLoops.
arguments
    loops
    options.MaxGrowth {mustBeNumeric} = []   % How far it must be able to grow; [] for the shape's size
    options.FigNum = []                      % Figure to plot in; [] for none, -1 for fast mode
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the FigNum option is given
% a value of -1, which is not a valid figure number.
flag_max_speed = 0; % The default. This runs code with all error checking
if isequal(options.FigNum,-1)
    flag_do_debug = 0; % Flag to plot the results for debugging
    flag_check_inputs = 0; % Flag to perform input checking
    flag_max_speed = 1;
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; % Flag to plot the results for debugging
    flag_check_inputs = 1; % Flag to perform input checking
    MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS");
    MATLABFLAG_VSKEL_FLAG_DO_DEBUG = getenv("MATLABFLAG_VSKEL_FLAG_DO_DEBUG");
    if ~isempty(MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VSKEL_FLAG_DO_DEBUG)
        flag_do_debug = str2double(MATLABFLAG_VSKEL_FLAG_DO_DEBUG);
        flag_check_inputs  = str2double(MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS);
    end
end

% flag_do_debug = 1;

if flag_do_debug % If debugging is on, print on entry/exit to the function
    st = dbstack; %#ok<*UNRCH>
    fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
end

%% check input arguments?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                   _
%  |_   _|                 | |
%    | |  _ __  _ __  _   _| |_ ___
%    | | | '_ \| '_ \| | | | __/ __|
%   _| |_| | | | |_) | |_| | |_\__ \
%  |_____|_| |_| .__/ \__,_|\__|___/
%              | |
%              |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if 0==flag_max_speed
    if flag_check_inputs
        % Check the MaxGrowth option: empty, or one finite number above 0
        if ~isempty(options.MaxGrowth) && (~isscalar(options.MaxGrowth) || ~isfinite(options.MaxGrowth) || options.MaxGrowth<=0)
            error('VSkel:openSpaceBadMaxGrowth', 'The MaxGrowth option must be one finite number above 0, or [] for the size of the shape.');
        end
    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed)
    if ~isempty(options.FigNum) % Did the user NOT give an empty figure number?
        figNum = options.FigNum;
        flag_do_plots = 1;
    end
end

%% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% The shape's loops, tidied, and which are outer loops and which holes
cleanLoops = fcn_VSkel_polytopeCleanLoops(loops, FigNum=-1);
cleanLoops = cleanLoops(:);
signedAreas = cellfun(@fcn_INTERNAL_signedArea, cleanLoops);
outerLoops = cleanLoops(signedAreas>0);
holeLoops  = cleanLoops(signedAreas<0);
if isempty(outerLoops)
    error('VSkel:openSpaceNoArea', 'The shape has no area, so it cannot be grown.');
end
allCorners = vertcat(outerLoops{:});
lowCorner = min(allCorners,[],1);
highCorner = max(allCorners,[],1);
shapeSize = max(highCorner - lowCorner);
maxGrowth = options.MaxGrowth;
if isempty(maxGrowth)
    maxGrowth = shapeSize;
end

% Which open space each outer loop stands in: 0 for the space outside the
% shape, or the number of the smallest hole it lies in (an island)
Nholes = numel(holeLoops);
holeAreas = abs(cellfun(@fcn_INTERNAL_signedArea, holeLoops));
spaceOfOuter = zeros(numel(outerLoops),1);
for ith_outer = 1:numel(outerLoops)
    flagInside = false(Nholes,1);
    for ith_hole = 1:Nholes
        flagInside(ith_hole) = mean(inpolygon(outerLoops{ith_outer}(:,1), outerLoops{ith_outer}(:,2), ...
            holeLoops{ith_hole}(:,1), holeLoops{ith_hole}(:,2)))>0.5 ...
            && fcn_INTERNAL_signedArea(outerLoops{ith_outer}) < holeAreas(ith_hole);
    end
    containingHoles = find(flagInside);
    if ~isempty(containingHoles)
        [~, smallest] = min(holeAreas(containingHoles));
        spaceOfOuter(ith_outer) = containingHoles(smallest);
    end
end

% Every open space, as a shape of its own: its walls are the shape's walls,
% run the other way round. (A hole that is closed on itself needs no box.)
spaces = cell(Nholes+1,1);
for ith_hole = 1:Nholes
    islands = cellfun(@flipud, outerLoops(spaceOfOuter==ith_hole), 'UniformOutput', false);
    [holeCuts, holeSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([{flipud(holeLoops{ith_hole})}; islands], FigNum=-1);
    spaces{ith_hole} = fcn_VSkel_storeSkeleton(holeCuts, holeSkeleton, FigNum=-1);
end

% The space outside, in a square box around the shape. The box's walls move
% in as the shape's move out; the result holds until they meet. If that is
% too soon (a sharp tip moves out fast), the box is made larger.
outsideLoops = cellfun(@flipud, outerLoops(spaceOfOuter==0), 'UniformOutput', false);
margin = 3*maxGrowth + shapeSize;
growthLimit = 0;
for ith_try = 1:20
    boxLow = lowCorner - margin;
    boxHigh = lowCorner + shapeSize + margin;
    boxLoop = [boxLow; boxHigh(1) boxLow(2); boxHigh; boxLow(1) boxHigh(2); boxLow];
    [outsideCuts, outsideSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([{boxLoop}; outsideLoops], FigNum=-1);
    outsideStored = fcn_VSkel_storeSkeleton(outsideCuts, outsideSkeleton, FigNum=-1);
    [spaces{Nholes+1}, growthLimit] = fcn_INTERNAL_removeBox(outsideStored, boxLow, boxHigh);
    if growthLimit >= maxGrowth
        break
    end
    margin = 2*margin;
end
if growthLimit < maxGrowth
    error('VSkel:openSpaceLimit', 'The shape could not be grown by %g: the box around it was reached at %g.', maxGrowth, growthLimit);
end

% All the spaces together: a stretch starts wherever any of them has an event
allCuts = cellfun(@(thisSpace) thisSpace.Cuts(:), spaces, 'UniformOutput', false);
allCuts = sort(vertcat(allCuts{:}));
allCuts = allCuts(allCuts < growthLimit);
sameTolerance = 1E-10*max(shapeSize, maxGrowth);
allCuts = allCuts([true; diff(allCuts) > sameTolerance]);
Nstretches = numel(allCuts);
storedGrowth.Cuts = allCuts;
storedGrowth.Base = cell(1,Nstretches);
storedGrowth.Direction = cell(1,Nstretches);
for ith_stretch = 1:Nstretches
    basePoints = zeros(0,2);
    directions = zeros(0,2);
    for ith_space = 1:numel(spaces)
        thisSpace = spaces{ith_space};
        thisDepth = find(thisSpace.Cuts <= allCuts(ith_stretch) + sameTolerance, 1, 'last');
        spacePoints = thisSpace.Base{thisDepth} + thisSpace.Direction{thisDepth}*max(0, allCuts(ith_stretch) - thisSpace.Cuts(thisDepth));
        [spacePoints, spaceDirections] = fcn_INTERNAL_turnAround(spacePoints, thisSpace.Direction{thisDepth});
        basePoints = [basePoints; spacePoints]; %#ok<AGROW>
        directions = [directions; spaceDirections]; %#ok<AGROW>
    end
    storedGrowth.Base{ith_stretch} = basePoints;
    storedGrowth.Direction{ith_stretch} = directions;
end

% Leave out events that do not change the outline (a line of open space with
% no width coming to its end): there the outline just goes on
flagKeep = true(Nstretches,1);
lastKept = 1;
for ith_stretch = 2:Nstretches
    basePoints = storedGrowth.Base{ith_stretch};
    if isequal(size(basePoints), size(storedGrowth.Base{lastKept}))
        expectedPoints = storedGrowth.Base{lastKept} + storedGrowth.Direction{lastKept}*(allCuts(ith_stretch) - allCuts(lastKept));
        directionChange = max(abs(storedGrowth.Direction{ith_stretch} - storedGrowth.Direction{lastKept}), [], 'all');
        placeChange = max(abs(basePoints - expectedPoints), [], 'all', 'omitnan');
        flagKeep(ith_stretch) = directionChange > 1E-6 || placeChange > 1E-6*max(shapeSize, maxGrowth);
    end
    if flagKeep(ith_stretch)
        lastKept = ith_stretch;
    end
end
allCuts = allCuts(flagKeep);
storedGrowth.Cuts = allCuts;
storedGrowth.Base = storedGrowth.Base(flagKeep);
storedGrowth.Direction = storedGrowth.Direction(flagKeep);
storedGrowth.GrowthLimit = growthLimit;

%% Plot the results (for debugging)?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____       _
%  |  __ \     | |
%  | |  | | ___| |__  _   _  __ _
%  | |  | |/ _ \ '_ \| | | |/ _` |
%  | |__| |  __/ |_) | |_| | (_| |
%  |_____/ \___|_.__/ \__,_|\__, |
%                            __/ |
%                           |___/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if flag_do_plots
    figHandle = figure(figNum);
    clf(figHandle);
    axesHandle = axes(figHandle);
    hold(axesHandle,'on');
    grid(axesHandle,'on');
    axis(axesHandle,'equal');

    % The outline after every event up to MaxGrowth, from dark to light, and
    % at MaxGrowth; the shape itself black
    shownGrowths = [allCuts(allCuts>0 & allCuts<maxGrowth); maxGrowth];
    lineColors = parula(numel(shownGrowths)+1);
    for ith_growth = 1:numel(shownGrowths)
        thisDepth = find(allCuts <= shownGrowths(ith_growth), 1, 'last');
        grownPoints = storedGrowth.Base{thisDepth} + storedGrowth.Direction{thisDepth}*(shownGrowths(ith_growth) - allCuts(thisDepth));
        plot(axesHandle, grownPoints(:,1), grownPoints(:,2), '-', 'Color', lineColors(ith_growth,:), 'LineWidth', 1);
    end
    plot(axesHandle, storedGrowth.Base{1}(:,1), storedGrowth.Base{1}(:,2), 'k-', 'LineWidth', 2);
    title(axesHandle, sprintf('Grown outward by up to %.3g: the outline after each event', maxGrowth), 'FontWeight','normal');
    xlabel(axesHandle, 'x');
    ylabel(axesHandle, 'y');
end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function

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

%% fcn_INTERNAL_signedArea
function signedArea = fcn_INTERNAL_signedArea(thisLoop)
% The area of a closed loop: above 0 when it runs counter-clockwise
signedArea = 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
end % Ends fcn_INTERNAL_signedArea

%% fcn_INTERNAL_removeBox
function [storedSpace, growthLimit] = fcn_INTERNAL_removeBox(storedSpace, boxLow, boxHigh)
% Takes the box's own loop out of every stretch, and drops the stretches
% from the first one in which the box no longer is a loop of its own (the
% shape has reached it); growthLimit is where that stretch starts. The box's
% corners move in at a speed of 1 along x and y, so its lower left corner is
% at boxLow + c, and its loop is the one through that corner; while nothing
% has reached it, that loop has just the four corners.
flagKeep = false(numel(storedSpace.Cuts),1);
growthLimit = 0;
boxSize = max(boxHigh - boxLow);
for ith_stretch = 1:numel(storedSpace.Cuts)
    growthLimit = storedSpace.Cuts(ith_stretch);
    basePoints = storedSpace.Base{ith_stretch};
    cornerNow = boxLow + storedSpace.Cuts(ith_stretch);
    boxRow = find(max(abs(basePoints - cornerNow),[],2) <= 1E-8*boxSize, 1);
    if isempty(boxRow)
        break
    end
    loopBreaks = [0; find(isnan(basePoints(:,1)))];
    boxLoop = find(loopBreaks < boxRow, 1, 'last');
    boxRows = loopBreaks(boxLoop)+1:loopBreaks(boxLoop+1);
    if numel(boxRows) ~= 6   % four corners, the first again, and the NaN row
        break
    end
    storedSpace.Base{ith_stretch}(boxRows,:) = [];
    storedSpace.Direction{ith_stretch}(boxRows,:) = [];
    flagKeep(ith_stretch) = true;
end
storedSpace.Cuts = storedSpace.Cuts(flagKeep);
storedSpace.Base = storedSpace.Base(flagKeep);
storedSpace.Direction = storedSpace.Direction(flagKeep);
end % Ends fcn_INTERNAL_removeBox

%% fcn_INTERNAL_turnAround
function [turnedPoints, turnedDirections] = fcn_INTERNAL_turnAround(points, directions)
% Runs every loop the other way round, from the walls of the open space back
% to the walls of the shape. Loops with no area (lines) are left out: open
% space of no width is not part of the outline.
turnedPoints = zeros(0,2);
turnedDirections = zeros(0,2);
loopBreaks = [0; find(isnan(points(:,1)))];
for ith_loop = 1:numel(loopBreaks)-1
    loopRows = loopBreaks(ith_loop)+1:loopBreaks(ith_loop+1)-1;
    if numel(loopRows) < 4
        continue
    end
    turnedPoints = [turnedPoints; flipud(points(loopRows,:)); NaN NaN]; %#ok<AGROW>
    turnedDirections = [turnedDirections; flipud(directions(loopRows,:)); 0 0]; %#ok<AGROW>
end
end % Ends fcn_INTERNAL_turnAround
