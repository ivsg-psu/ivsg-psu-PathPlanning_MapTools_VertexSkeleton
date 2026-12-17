function [outlines, cuts, expansions, touching, groups] = fcn_VSkel_fieldAtValue(field, value, options)
% fcn_VSkel_fieldAtValue
% Draws a field of shapes (from fcn_VSkel_fieldBuild) at one value, in one
% of two ways:
%   'cut'       (the default): every member is cut by the same amount c =
%               value. Thin members vanish first.
%   'expansion' every member is grown from its own seed by the same
%               amount e = value, so each is drawn at its own cut
%               c = Z - e, where Z is the cut at which e = 0 (the member's
%               final cut, unless ExpansionZeroCut gives one Z for all).
%               At e = 0 each member is its seed; at e = its final cut,
%               its original shape; past that, it grows beyond it.
% For each member, the expansion is e = Z - c in both ways.
%
% A member drawn at a cut c:
%   0 <= c < final cut: its outline, read exactly from its stored skeleton
%       (fcn_VSkel_shapeAtCut)
%   c >= final cut: gone (an empty outline), unless ShowLeftovers is true,
%       which gives its seed (the points and segments left at its final
%       cut). With 'expansion', the seed is always given at e = 0.
%   c < 0: grown outward past the original: each original corner moves by
%       c times its unit-cut vector, which moves every wall outward by -c.
%       This is exact until the member's first outward event
%       (fcn_VSkel_polytopeFirstOutwardCut), where the outline would start
%       to cross itself; so a member stops growing there: it is drawn at
%       that event, its cut and expansion say so, and one warning is given
%       for each such member (identifier
%       'VSkel:fieldAtValue:pastFirstOutwardEvent').
%
% "Growing" below means a larger expansion ('expansion') or a smaller cut
% ('cut'): the direction in which members get bigger and may meet.
%
% FORMAT:
%
%       [outlines, cuts, expansions, touching, groups] = fcn_VSkel_fieldAtValue(field, value, ...
%           (Alignment=alignment), (Contact=contact), (ExpansionZeroCut=expansionZeroCut), ...
%           (ShowLeftovers=showLeftovers), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs.
%
% INPUTS:
%
%      field: a field of shapes, as given by fcn_VSkel_fieldBuild.
%
%      value: one number: the common cut (Alignment 'cut') or the common
%      expansion (Alignment 'expansion').
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      Alignment: 'cut' (the default) or 'expansion', as above.
%
%      Contact: what happens where members meet (D066, D069):
%         'overlap' (the default): each member is drawn whole, on its own
%            skeleton, so members may overlap; the touching output says
%            which ones meet.
%         'merge': members that touch (directly or through others) are
%            drawn as one shape, the union of their outlines at this value
%            (each still grown on its own skeleton).
%         'mergeSkeleton': members that touch become one new shape at the
%            moment they first touched, with its own skeleton, and the
%            rest of the growth is that new shape growing. Limits: a group
%            is merged once, at the first touch of any two of its members
%            (later joins in the same group are not re-merged), and a new
%            shape that cannot be skeletonized (for example two shapes
%            touching only at a corner) falls back to 'merge', with the
%            warning 'VSkel:fieldAtValue:mergeSkeletonFailed'.
%         'stop': the whole field stops growing at the first touch
%            anywhere: if any members touch at this value, every member is
%            drawn at the value where the first two touched.
%
%      ExpansionZeroCut: one number, the cut at which e = 0 for every
%      member. If empty (the default), each member's own final cut, as in
%      fcn_VSkel_plotLabels.
%
%      ShowLeftovers: true to give a member's seed when it is cut at or
%      past its final cut; false (the default) to give an empty outline.
%
%      FigNum: a figure number to plot the field in. If empty (the
%      default), no plot is made. If set to -1, skips the input checks
%      below and debugging, makes no plot, and runs as fast as it can. The
%      checks in the arguments block (value is one number; Alignment and
%      Contact are known words) always run.
%
% OUTPUTS:
%
%      outlines: an N-by-1 cell array, one entry per member: a P-by-2
%      matrix of xy points, each closed loop (or seed point) followed by a
%      NaN row, as fcn_VSkel_shapeAtCut gives it; zeros(0,2) when the
%      member is gone. With 'merge' or 'mergeSkeleton', every member of a
%      group gets the group's one outline.
%
%      cuts: an N-by-1 array, the cut c each member is drawn at (for a
%      member stopped at its first outward event, or a field stopped by
%      'stop', the cut where it stopped).
%
%      expansions: an N-by-1 array, each member's expansion e = Z - c.
%
%      touching: a K-by-2 array of member numbers [i j], i < j, one row
%      for each pair of members whose outlines overlap or touch (their
%      boundaries within a tiny tolerance of each other, 1E-9 of the
%      field's size). For 'overlap', found only when this output is asked
%      for, since it costs far more than the outlines.
%
%      groups: a cell array of row vectors of member numbers: the members
%      that touch, directly or through others, each group once (a member
%      that touches nobody is a group of its own).
%
% DEPENDENCIES:
%
%      fcn_VSkel_checkInput
%      fcn_VSkel_shapeAtCut
%      fcn_VSkel_polytopeFindVertexSkeleton, fcn_VSkel_storeSkeleton,
%      fcn_VSkel_polytopeFirstOutwardCut (for 'mergeSkeleton')
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_VSkel_fieldAtValue for a full test suite.
%
% This function was written on 2026_12_17 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write, card #1 (fields of shapes) plan step 1, W035; design
%   % Documents/Documentation_VertexSkeleton_fields.md, D065-D068
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - a member grown past its first outward event stops there (Q174 A);
%   % Contact 'merge', 'mergeSkeleton' and 'stop' (Q166 C, Q167); the
%   % groups output (card #1 plan step 3, D069)

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
% - 'mergeSkeleton' merges each group once; a group that grows by later
%   % joins is not re-merged at each join
% - 2D only, as the rest of the library


% Declare the inputs. value, Alignment and Contact are checked here, every
% call. The other inputs are only named, with the option defaults: the
% rest of the checks are in the gated section below, which can be skipped
% with FigNum=-1 or the MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS variable.
arguments
    field
    value {fcn_VSkel_checkInput(value,'1column_of_numbers',[1 1])}
    options.Alignment {mustBeMember(options.Alignment,{'cut','expansion'})} = 'cut'      % One cut for all, or one expansion for all
    options.Contact {mustBeMember(options.Contact,{'overlap','merge','mergeSkeleton','stop'})} = 'overlap' % Where members meet
    options.ExpansionZeroCut = []   % The cut at which e = 0 for all; [] for each member's final cut
    options.ShowLeftovers = false   % At or past the final cut: give the seed
    options.FigNum = []             % Figure to plot in; [] for none, -1 for fast mode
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
    debug_figNum = 999978; %#ok<NASGU>
else
    debug_figNum = []; %#ok<NASGU>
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
        % The number of inputs and the option names are checked by the
        % arguments block above

        % Check the field input: the fields fcn_VSkel_fieldBuild gives
        if ~isstruct(field) || isempty(field) || ~all(isfield(field, {'Stored','FinalCut','FirstOutwardCut','Seed'}))
            error('VSkel:fieldAtValueBadField', 'The field input must be a field of shapes, as given by fcn_VSkel_fieldBuild.');
        end

        % Check the ExpansionZeroCut option: empty, or one number
        if ~isempty(options.ExpansionZeroCut)
            fcn_VSkel_checkInput(options.ExpansionZeroCut,'1column_of_numbers',[1 1]);
        end

        % Check the ShowLeftovers option: true or false
        if ~isscalar(options.ShowLeftovers) || ~(islogical(options.ShowLeftovers) || isnumeric(options.ShowLeftovers))
            error('VSkel:fieldAtValueBadLeftovers', 'The ShowLeftovers option must be true or false.');
        end
    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed)
    temp = options.FigNum;
    if ~isempty(temp) % Did the user NOT give an empty figure number?
        figNum = temp;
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

Nmembers = numel(field);
finalCuts = reshape([field.FinalCut], Nmembers, 1);

% Z: the cut at which each member's expansion is 0
if isempty(options.ExpansionZeroCut)
    zeroCuts = finalCuts;
else
    zeroCuts = options.ExpansionZeroCut*ones(Nmembers,1);
end
settings.Alignment = options.Alignment;
settings.ZeroCuts = zeroCuts;
settings.ShowLeftovers = options.ShowLeftovers;

% Every member at this value, each on its own skeleton
[outlines, cuts, expansions, flagCapped] = fcn_INTERNAL_outlinesAt(field, 1:Nmembers, value, settings);

% Where members meet
touching = [];
groups = num2cell((1:Nmembers)');
switch options.Contact
    case 'overlap'
        % Nothing to change: members are drawn whole

    case 'stop'
        % The whole field stops at the first touch anywhere (Q167)
        touching = fcn_INTERNAL_findTouching(outlines);
        if ~isempty(touching)
            stopValue = fcn_INTERNAL_firstTouchValue(field, 1:Nmembers, value, settings, finalCuts);
            [outlines, cuts, expansions, flagCapped] = fcn_INTERNAL_outlinesAt(field, 1:Nmembers, stopValue, settings);
            touching = [];
        end

    case 'merge'
        % Members that touch are drawn as the union of their outlines
        touching = fcn_INTERNAL_findTouching(outlines);
        groups = fcn_INTERNAL_groupsFromPairs(touching, Nmembers);
        for ith_group = 1:numel(groups)
            theseMembers = groups{ith_group};
            if numel(theseMembers) > 1
                mergedOutline = fcn_INTERNAL_unionOutline(outlines(theseMembers));
                outlines(theseMembers) = {mergedOutline};
            end
        end

    case 'mergeSkeleton'
        % Members that touch become one new shape when they first touched,
        % with its own skeleton; the rest of the growth is that shape's
        touching = fcn_INTERNAL_findTouching(outlines);
        groups = fcn_INTERNAL_groupsFromPairs(touching, Nmembers);
        for ith_group = 1:numel(groups)
            theseMembers = groups{ith_group};
            if numel(theseMembers) > 1
                [outlines, cuts, expansions, flagCapped] = fcn_INTERNAL_mergeGroupSkeleton(field, theseMembers, value, settings, ...
                    finalCuts, outlines, cuts, expansions, flagCapped);
            end
        end
end

% One warning for each member that stopped at its first outward event
for ith_member = find(flagCapped(:))'
    warning('VSkel:fieldAtValue:pastFirstOutwardEvent', ...
        ['Member %d (%s) was to be grown past its first outward event (%.4g), where its outline would start to ' ...
        'cross itself: it stops growing at the event.'], ith_member, field(ith_member).Name, field(ith_member).FirstOutwardCut);
end

% Which members touch, for the output (for 'overlap' and 'stop', only
% when asked for: it is the slow part)
if nargout >= 4 && isempty(touching)
    touching = fcn_INTERNAL_findTouching(outlines);
end
if nargout >= 5 && any(strcmp(options.Contact, {'overlap','stop'}))
    groups = fcn_INTERNAL_groupsFromPairs(touching, Nmembers);
end
if isempty(touching)
    touching = zeros(0,2);
end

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

    warningState = warning('off','MATLAB:polyshape:repairedBySimplify');
    for ith_member = 1:Nmembers
        % Each member's original outline thin gray; its outline at this
        % value filled blue (holes left open), or its seed as red dots
        startPoints = field(ith_member).Stored.Base{1};
        if ~isempty(startPoints)
            plot(axesHandle, startPoints(:,1), startPoints(:,2), '-', 'Color', 0.6*[1 1 1], 'LineWidth', 1);
        end
        thisOutline = outlines{ith_member};
        if fcn_INTERNAL_hasArea(thisOutline)
            plot(axesHandle, fcn_INTERNAL_outlineShape(thisOutline), 'FaceColor', [0.7 0.82 0.95], 'FaceAlpha', 0.6, ...
                'EdgeColor', [0 0.25 0.6], 'LineWidth', 1.5);
        elseif ~isempty(thisOutline)
            plot(axesHandle, thisOutline(:,1), thisOutline(:,2), '.-', 'Color', [0.8 0.1 0.1], 'LineWidth', 2, 'MarkerSize', 16);
        end
    end
    warning(warningState);
    if strcmp(options.Alignment,'cut')
        title(axesHandle, sprintf('A field of %d shapes, every one cut by %g', Nmembers, value), 'FontWeight','normal');
    else
        title(axesHandle, sprintf('A field of %d shapes, every one grown from its seed by %g', Nmembers, value), 'FontWeight','normal');
    end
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

%% fcn_INTERNAL_outlinesAt
function [outlines, cuts, expansions, flagCapped] = fcn_INTERNAL_outlinesAt(field, memberList, value, settings)
% Each listed member at the value, on its own skeleton (no warnings here:
% flagCapped says which members stopped at their first outward event)
Nlisted = numel(memberList);
outlines = cell(Nlisted,1);
cuts = zeros(Nlisted,1);
flagCapped = false(Nlisted,1);
zeroCuts = settings.ZeroCuts(memberList);

% The cut each member is drawn at
if strcmp(settings.Alignment,'cut')
    cuts(:) = value;
else
    cuts = zeroCuts - value;
end

for ith_listed = 1:Nlisted
    thisMember = field(memberList(ith_listed));
    thisCut = cuts(ith_listed);
    % A small tolerance, so a cut given exactly at the final cut counts as
    % at it (rounding in Z - e must not make the seed disappear)
    finalTolerance = 1E-9*max(1, thisMember.FinalCut);

    if thisCut < 0
        % Grown outward past the original: the first stretch, extended
        % backwards (its corners moved by the cut times their unit-cut
        % vectors). Past the member's first outward event its outline
        % would cross itself, so it stops growing there (Q174 A, D069).
        if thisCut < thisMember.FirstOutwardCut
            thisCut = thisMember.FirstOutwardCut;
            cuts(ith_listed) = thisCut;
            flagCapped(ith_listed) = true;
        end
        outlines{ith_listed} = thisMember.Stored.Base{1} + thisMember.Stored.Direction{1}*(thisCut - thisMember.Stored.Cuts(1));
    elseif thisCut < thisMember.FinalCut - finalTolerance
        % Inside the skeleton: read exactly from the stored skeleton
        outlines{ith_listed} = fcn_VSkel_shapeAtCut(thisMember.Stored, thisCut, FigNum=-1);
    else
        % At or past the final cut: the seed, or nothing
        flagIsSeed = strcmp(settings.Alignment,'expansion') && abs(thisCut - thisMember.FinalCut) <= finalTolerance;
        if flagIsSeed || settings.ShowLeftovers
            outlines{ith_listed} = thisMember.Seed;
        else
            outlines{ith_listed} = zeros(0,2);
        end
    end
end
expansions = zeroCuts - cuts;
end % Ends fcn_INTERNAL_outlinesAt

%% fcn_INTERNAL_firstTouchValue
function touchValue = fcn_INTERNAL_firstTouchValue(field, memberList, value, settings, finalCuts)
% The value at which the listed members first touched, found by halving
% the interval between a value where they do not touch (the least grown:
% expansion 0, or a cut where every member is gone) and the given value,
% where they do. Touching only grows as the members grow, so halving
% works. The value returned is on the touching side.
if strcmp(settings.Alignment,'expansion')
    leastGrown = 0;
else
    leastGrown = max(finalCuts(memberList));
end
[startOutlines] = fcn_INTERNAL_outlinesAt(field, memberList, leastGrown, settings);
if ~isempty(fcn_INTERNAL_findTouching(startOutlines))
    % They touch even when least grown: that is the first touch
    touchValue = leastGrown;
    return
end
apartValue = leastGrown;
touchValue = value;
tolerance = 1E-10*max(1, max(abs(finalCuts)));
for ith_step = 1:60
    if abs(touchValue - apartValue) <= tolerance
        break
    end
    middleValue = (apartValue + touchValue)/2;
    middleOutlines = fcn_INTERNAL_outlinesAt(field, memberList, middleValue, settings);
    if isempty(fcn_INTERNAL_findTouching(middleOutlines))
        apartValue = middleValue;
    else
        touchValue = middleValue;
    end
end
end % Ends fcn_INTERNAL_firstTouchValue

%% fcn_INTERNAL_mergeGroupSkeleton
function [outlines, cuts, expansions, flagCapped] = fcn_INTERNAL_mergeGroupSkeleton(field, theseMembers, value, settings, ...
    finalCuts, outlines, cuts, expansions, flagCapped)
% One group of touching members becomes one new shape at its first touch:
% the union of the members' outlines there gets its own skeleton, and the
% new shape grows by the rest of the growth (as a negative cut of its own
% skeleton, stopped at its own first outward event). If the union cannot
% be skeletonized, the group falls back to 'merge' (the union at this
% value), with a warning.
touchValue = fcn_INTERNAL_firstTouchValue(field, theseMembers, value, settings, finalCuts);
% At the first touch the members may still be a hair apart (touching is
% judged within a tiny tolerance), so they are joined a tiny step of
% growth later (1E-7 of the size), where they surely overlap, but never
% past the value asked for. Growing means a larger expansion or a smaller
% cut.
if strcmp(settings.Alignment,'expansion')
    growthSign = 1;
else
    growthSign = -1;
end
joinValue = touchValue + growthSign*1E-7*max(1, max(abs(finalCuts(theseMembers))));
if growthSign*(joinValue - value) > 0
    joinValue = value;
end
touchValue = joinValue;
touchOutlines = fcn_INTERNAL_outlinesAt(field, theseMembers, touchValue, settings);
mergedLoops = fcn_INTERNAL_unionLoops(touchOutlines);

% How much more the field grows after the first touch (a positive amount)
remainingGrowth = abs(value - touchValue);

try
    mergedOutline = zeros(0,2);
    for ith_region = 1:numel(mergedLoops)
        [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(mergedLoops{ith_region}, FigNum=-1);
        storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
        thisCut = -remainingGrowth;
        firstOutwardCut = fcn_VSkel_polytopeFirstOutwardCut(vertexSkeleton, FigNum=-1);
        if thisCut < firstOutwardCut
            thisCut = firstOutwardCut;
            flagCapped(theseMembers(1)) = true;
        end
        mergedOutline = [mergedOutline; storedSkeleton.Base{1} + storedSkeleton.Direction{1}*(thisCut - storedSkeleton.Cuts(1))]; %#ok<AGROW>
    end
catch errorInfo
    warning('VSkel:fieldAtValue:mergeSkeletonFailed', ...
        'The shape made by joining members %s could not be skeletonized (%s); they are drawn merged instead.', ...
        mat2str(theseMembers), errorInfo.message);
    mergedOutline = fcn_INTERNAL_unionOutline(outlines(theseMembers));
end
outlines(theseMembers) = {mergedOutline};

% The members' cuts and expansions: where each was when the group formed,
% moved on by the rest of the growth
[~, touchCuts] = fcn_INTERNAL_outlinesAt(field, theseMembers, touchValue, settings);
cuts(theseMembers) = touchCuts - remainingGrowth;
expansions(theseMembers) = settings.ZeroCuts(theseMembers) - cuts(theseMembers);
end % Ends fcn_INTERNAL_mergeGroupSkeleton

%% fcn_INTERNAL_unionLoops
function regionLoops = fcn_INTERNAL_unionLoops(outlineList)
% The union of outlines (each loops with NaN rows between them) as one
% cell array per region, each a cell of closed loops: the outer loop
% counter-clockwise first, then its holes clockwise, as
% fcn_VSkel_polytopeFindVertexSkeleton takes them. Outlines with no area
% (seeds) are left out.
warningState = warning('off','MATLAB:polyshape:repairedBySimplify');
restoreWarnings = onCleanup(@() warning(warningState));
unionShape = polyshape();
for ith_outline = 1:numel(outlineList)
    unionShape = union(unionShape, fcn_INTERNAL_outlineShape(outlineList{ith_outline}));
end
regionShapes = regions(unionShape);
regionLoops = cell(numel(regionShapes),1);
for ith_region = 1:numel(regionShapes)
    thisRegion = regionShapes(ith_region);
    outerLoops = {};
    holeLoops = {};
    for ith_boundary = 1:numboundaries(thisRegion)
        [x, y] = boundary(thisRegion, ith_boundary);
        thisLoop = [x y];
        if ~isequal(thisLoop(1,:), thisLoop(end,:))
            thisLoop(end+1,:) = thisLoop(1,:); %#ok<AGROW>
        end
        signedArea = 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
        if ishole(thisRegion, ith_boundary)
            if signedArea > 0
                thisLoop = flipud(thisLoop);
            end
            holeLoops{end+1} = thisLoop; %#ok<AGROW>
        else
            if signedArea < 0
                thisLoop = flipud(thisLoop);
            end
            outerLoops{end+1} = thisLoop; %#ok<AGROW>
        end
    end
    regionLoops{ith_region} = [outerLoops, holeLoops];
end
end % Ends fcn_INTERNAL_unionLoops

%% fcn_INTERNAL_unionOutline
function mergedOutline = fcn_INTERNAL_unionOutline(outlineList)
% The union of outlines, as one outline (closed loops with NaN rows). If
% none has area (only seeds), the seeds are kept together.
regionLoops = fcn_INTERNAL_unionLoops(outlineList);
mergedOutline = zeros(0,2);
for ith_region = 1:numel(regionLoops)
    for ith_loop = 1:numel(regionLoops{ith_region})
        mergedOutline = [mergedOutline; regionLoops{ith_region}{ith_loop}; nan nan]; %#ok<AGROW>
    end
end
if isempty(mergedOutline)
    mergedOutline = vertcat(outlineList{:});
end
end % Ends fcn_INTERNAL_unionOutline

%% fcn_INTERNAL_groupsFromPairs
function groups = fcn_INTERNAL_groupsFromPairs(touching, Nmembers)
% The members that touch, directly or through others: each group a row
% vector of member numbers; a member that touches nobody is its own group
groupOf = 1:Nmembers;
for ith_pair = 1:size(touching,1)
    oldGroup = groupOf(touching(ith_pair,2));
    newGroup = groupOf(touching(ith_pair,1));
    groupOf(groupOf==oldGroup) = newGroup;
end
groupNumbers = unique(groupOf, 'stable');
groups = cell(numel(groupNumbers),1);
for ith_group = 1:numel(groupNumbers)
    groups{ith_group} = find(groupOf==groupNumbers(ith_group));
end
end % Ends fcn_INTERNAL_groupsFromPairs

%% fcn_INTERNAL_findTouching
function touching = fcn_INTERNAL_findTouching(outlines)
% The pairs of members whose outlines overlap or touch. Two members touch
% when their areas overlap (polyshape's overlaps), or when a corner of one
% lies within a tiny tolerance of an edge of the other (overlaps alone
% misses shapes that only share an edge or a corner), or when a seed
% point of one lies inside the other.
Nmembers = numel(outlines);
touching = zeros(0,2);

% The tolerance: a tiny share of the size of everything drawn
allPoints = vertcat(outlines{:});
allPoints = allPoints(~isnan(allPoints(:,1)),:);
if isempty(allPoints)
    return
end
tolerance = 1E-9*max(1, max(max(allPoints,[],1) - min(allPoints,[],1)));

% Each member's area as a polyshape (empty for gone members and seeds)
warningState = warning('off','MATLAB:polyshape:repairedBySimplify');
restoreWarnings = onCleanup(@() warning(warningState));
memberShapes = repmat(polyshape(), Nmembers, 1);
for ith_member = 1:Nmembers
    memberShapes(ith_member) = fcn_INTERNAL_outlineShape(outlines{ith_member});
end

for ith_member = 1:Nmembers-1
    for jth_member = ith_member+1:Nmembers
        if isempty(outlines{ith_member}) || isempty(outlines{jth_member})
            continue
        end
        flagTouch = false;
        if memberShapes(ith_member).NumRegions>0 && memberShapes(jth_member).NumRegions>0
            flagTouch = overlaps(memberShapes(ith_member), memberShapes(jth_member));
        end
        if ~flagTouch
            flagTouch = fcn_INTERNAL_pointsNear(outlines{ith_member}, outlines{jth_member}, memberShapes(jth_member), tolerance) || ...
                fcn_INTERNAL_pointsNear(outlines{jth_member}, outlines{ith_member}, memberShapes(ith_member), tolerance);
        end
        if flagTouch
            touching(end+1,:) = [ith_member jth_member]; %#ok<AGROW>
        end
    end
end
end % Ends fcn_INTERNAL_findTouching

%% fcn_INTERNAL_pointsNear
function flagNear = fcn_INTERNAL_pointsNear(pointsA, outlineB, shapeB, tolerance)
% True when a point of outline A lies inside shape B, or within the
% tolerance of an edge (or point) of outline B. Outlines are loops or
% points with NaN rows between them.
pointsA = pointsA(~isnan(pointsA(:,1)),:);
flagNear = false;
if shapeB.NumRegions>0 && any(isinterior(shapeB, pointsA(:,1), pointsA(:,2)))
    flagNear = true;
    return
end
% The edges of B: each pair of points next to each other (a NaN row ends
% a loop; a lone point gives an edge of length 0)
for ith_row = 1:size(outlineB,1)
    startPoint = outlineB(ith_row,:);
    if isnan(startPoint(1))
        continue
    end
    if ith_row < size(outlineB,1) && ~isnan(outlineB(ith_row+1,1))
        endPoint = outlineB(ith_row+1,:);
    else
        endPoint = startPoint;
    end
    edgeVector = endPoint - startPoint;
    edgeShare = max(0, min(1, ((pointsA - startPoint)*edgeVector')/max(edgeVector*edgeVector', eps)));
    nearestPoints = startPoint + edgeShare*edgeVector;
    if any(vecnorm(pointsA - nearestPoints, 2, 2) <= tolerance)
        flagNear = true;
        return
    end
end
end % Ends fcn_INTERNAL_pointsNear

%% fcn_INTERNAL_outlineShape
function shape = fcn_INTERNAL_outlineShape(outlinePoints)
% The area an outline encloses, as a polyshape: its loops with area only
% (loops of a line segment or a point are left out, so polyshape has
% nothing to remove), counter-clockwise loops joined, clockwise loops
% (holes) taken away; an empty polyshape if none has area
warningState = warning('off','MATLAB:polyshape:repairedBySimplify');
restoreWarnings = onCleanup(@() warning(warningState));
shape = polyshape();
holes = polyshape();
loopBreaks = [0; find(isnan(outlinePoints(:,1))); size(outlinePoints,1)+1];
for ith_loop = 1:numel(loopBreaks)-1
    thisLoop = outlinePoints(loopBreaks(ith_loop)+1:loopBreaks(ith_loop+1)-1, :);
    if size(thisLoop,1) < 4
        continue
    end
    loopArea = 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
    if loopArea > 0
        shape = union(shape, polyshape(thisLoop(1:end-1,:)));
    elseif loopArea < 0
        holes = union(holes, polyshape(flipud(thisLoop(1:end-1,:))));
    end
end
if holes.NumRegions > 0
    shape = subtract(shape, holes);
end
end % Ends fcn_INTERNAL_outlineShape

%% fcn_INTERNAL_hasArea
function flagHasArea = fcn_INTERNAL_hasArea(outlinePoints)
% True when an outline has a loop that encloses area (more than 3 rows
% between NaN rows, and a non-zero shoelace area)
flagHasArea = false;
loopBreaks = [0; find(isnan(outlinePoints(:,1))); size(outlinePoints,1)+1];
for ith_loop = 1:numel(loopBreaks)-1
    thisLoop = outlinePoints(loopBreaks(ith_loop)+1:loopBreaks(ith_loop+1)-1, :);
    if size(thisLoop,1) >= 4
        loopArea = 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
        if abs(loopArea) > 0
            flagHasArea = true;
            return
        end
    end
end
end % Ends fcn_INTERNAL_hasArea
