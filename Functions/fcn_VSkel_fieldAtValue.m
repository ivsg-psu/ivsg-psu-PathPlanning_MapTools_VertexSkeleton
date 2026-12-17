function [outlines, cuts, expansions, touching] = fcn_VSkel_fieldAtValue(field, value, options)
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
%       (fcn_VSkel_polytopeFirstOutwardCut); past it, one warning is given
%       for each member (identifier 'VSkel:fieldAtValue:pastFirstOutwardEvent').
%
% FORMAT:
%
%       [outlines, cuts, expansions, touching] = fcn_VSkel_fieldAtValue(field, value, ...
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
%      Contact: what happens where members meet. 'overlap' (the default):
%      each member is drawn whole, on its own skeleton, so members may
%      overlap; the touching output says which ones meet. 'merge' (touching
%      members become one shape, with the skeleton of that union found anew)
%      and 'stop' (each member stops where it first touches another) are
%      planned (card #1 plan step 3) and are an error for now.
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
%      member is gone.
%
%      cuts: an N-by-1 array, the cut c each member is drawn at.
%
%      expansions: an N-by-1 array, each member's expansion e = Z - c.
%
%      touching: a K-by-2 array of member numbers [i j], i < j, one row
%      for each pair of members whose outlines overlap or touch (their
%      boundaries within a tiny tolerance of each other, 1E-9 of the
%      field's size). Found only when this output is asked for, since it
%      costs far more than the outlines.
%
% DEPENDENCIES:
%
%      fcn_VSkel_checkInput
%      fcn_VSkel_shapeAtCut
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

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
% - Contact 'merge' and 'stop' (card #1 plan step 3, D066)
% - 2D only, as the rest of the library


% Declare the inputs. value, Alignment and Contact are checked here, every
% call. The other inputs are only named, with the option defaults: the
% rest of the checks are in the gated section below, which can be skipped
% with FigNum=-1 or the MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS variable.
arguments
    field
    value {fcn_VSkel_checkInput(value,'1column_of_numbers',[1 1])}
    options.Alignment {mustBeMember(options.Alignment,{'cut','expansion'})} = 'cut'      % One cut for all, or one expansion for all
    options.Contact {mustBeMember(options.Contact,{'overlap','merge','stop'})} = 'overlap' % Where members meet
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

% Only 'overlap' is built so far (a cheap check, kept in fast mode too)
if ~strcmp(options.Contact,'overlap')
    error('VSkel:fieldContactNotBuilt', ['Contact=''%s'' is planned but not built yet (card #1 plan step 3); ' ...
        'use Contact=''overlap''.'], options.Contact);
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

% The cut each member is drawn at, and its expansion
if strcmp(options.Alignment,'cut')
    cuts = value*ones(Nmembers,1);
else
    cuts = zeroCuts - value;
end
expansions = zeroCuts - cuts;

outlines = cell(Nmembers,1);
for ith_member = 1:Nmembers
    thisMember = field(ith_member);
    thisCut = cuts(ith_member);
    % A small tolerance, so a cut given exactly at the final cut counts as
    % at it (rounding in Z - e must not make the seed disappear)
    finalTolerance = 1E-9*max(1, thisMember.FinalCut);

    if thisCut < 0
        % Grown outward past the original: the first stretch, extended
        % backwards (its corners moved by the cut times their unit-cut
        % vectors)
        outlines{ith_member} = thisMember.Stored.Base{1} + thisMember.Stored.Direction{1}*(thisCut - thisMember.Stored.Cuts(1));
        if thisCut < thisMember.FirstOutwardCut
            warning('VSkel:fieldAtValue:pastFirstOutwardEvent', ...
                'Member %d (%s) is grown to a cut of %.4g, past its first outward event (%.4g): beyond it, its outline crosses itself.', ...
                ith_member, thisMember.Name, thisCut, thisMember.FirstOutwardCut);
        end
    elseif thisCut < thisMember.FinalCut - finalTolerance
        % Inside the skeleton: read exactly from the stored skeleton
        outlines{ith_member} = fcn_VSkel_shapeAtCut(thisMember.Stored, thisCut, FigNum=-1);
    else
        % At or past the final cut: the seed, or nothing
        flagIsSeed = strcmp(options.Alignment,'expansion') && abs(thisCut - thisMember.FinalCut) <= finalTolerance;
        if flagIsSeed || options.ShowLeftovers
            outlines{ith_member} = thisMember.Seed;
        else
            outlines{ith_member} = zeros(0,2);
        end
    end
end

% Which members touch (only when asked for: it is the slow part)
if nargout >= 4
    touching = fcn_INTERNAL_findTouching(outlines);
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
            plot(axesHandle, polyshape(thisOutline(:,1), thisOutline(:,2)), 'FaceColor', [0.7 0.82 0.95], 'FaceAlpha', 0.6, ...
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
%  |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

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
    if fcn_INTERNAL_hasArea(outlines{ith_member})
        memberShapes(ith_member) = polyshape(outlines{ith_member}(:,1), outlines{ith_member}(:,2));
    end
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
