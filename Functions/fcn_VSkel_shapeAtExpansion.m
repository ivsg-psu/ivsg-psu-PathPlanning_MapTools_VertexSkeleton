function [outlinePoints, thisCut, flagStopped] = fcn_VSkel_shapeAtExpansion(storedSkeleton, thisExpansion, options)
% fcn_VSkel_shapeAtExpansion
% The outline of one shape grown from its seed by the expansion e, read
% from a skeleton stored by fcn_VSkel_storeSkeleton. The shape is drawn at
% the cut c = Z - e, where Z is the cut at which e = 0 (the skeleton's
% final cut, unless ExpansionZeroCut is given).
%
% With PruneLevels = N, the skeleton is first pruned by depth (Sean's
% rule, D067-D068): every vertex path of depths 1..N (the first N stretches
% of cut, between the events) is removed. The pruned skeleton is the same
% as the full one from its seed out to the start of depth N+1, so there it
% gives the same outline, exactly. Further out it has no more branches:
% its vertices keep moving outward along their own unit-cut vectors, so
% it stays a sharp-cornered shape with the fewer vertices of depth N+1.
% With N = 0 nothing is pruned: inside the shape this is
% fcn_VSkel_shapeAtCut, and outside it (c < 0) the shape grown outward as
% the plotting tools grow it.
%
% Growing outward is exact only until a wall shrinks to zero length (the
% outline would then cross itself), the first outward event of the
% outline being extended. Past it, the shape stops growing there (as in
% the fields, Q174 A): it is drawn at that event, thisCut says so, and a
% warning is given (identifier 'VSkel:shapeAtExpansion:pastFirstOutwardEvent').
%
% FORMAT:
%
%       [outlinePoints, thisCut, flagStopped] = fcn_VSkel_shapeAtExpansion(storedSkeleton, thisExpansion, ...
%           (PruneLevels=pruneLevels), (ExpansionZeroCut=expansionZeroCut), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs.
%
% INPUTS:
%
%      storedSkeleton: a stored skeleton, as given by fcn_VSkel_storeSkeleton
%      (fields Cuts, Base, Direction).
%
%      thisExpansion: one number, the expansion e from the seed. A negative
%      e (cut past the final cut) gives an empty outline.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      PruneLevels: how many depths to prune, a whole number 0 or more
%      (default 0). At most the number of depths that still have area
%      minus 1 (the last stretch with area cannot be removed).
%
%      ExpansionZeroCut: one number, the cut at which e = 0; if empty (the
%      default), the skeleton's final cut, storedSkeleton.Cuts(end).
%
%      FigNum: a figure number to plot the outline in, over the shape at
%      cut 0 (thin grey). If empty (the default), no plot is made. If set
%      to -1, skips the input checks below and debugging, makes no plot,
%      and runs as fast as it can. The checks in the arguments block
%      (thisExpansion is one number; PruneLevels is a whole number 0 or
%      more) always run.
%
% OUTPUTS:
%
%      outlinePoints: a P-by-2 matrix of xy points: each loop, closed, with
%      a NaN row after each loop, as fcn_VSkel_shapeAtCut gives it;
%      zeros(0,2) when the shape is gone.
%
%      thisCut: the cut the outline is drawn at (Z - e, or the first
%      outward event where the shape stopped).
%
%      flagStopped: true when the shape stopped at its first outward event.
%
% DEPENDENCIES:
%
%      fcn_VSkel_checkInput
%      fcn_VSkel_shapeAtCut
%      fcn_VSkel_polytopeFirstOutwardCut
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_VSkel_shapeAtExpansion for a full test suite.
%
% This function was written on 2026_12_17 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write, card #1 (fields of shapes) plan step 4, W035; Q168 A,
%   % pruning by depth (D067, D068)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the first outward event now comes from fcn_VSkel_polytopeFirstOutwardCut
%   % (its Outline option), which took over this function's check: one
%   % rule in one place (B036, Q176 A, VertexSkeleton card #2)

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
% - 2D only, as the rest of the library


% Declare the inputs. thisExpansion and PruneLevels are checked here,
% every call. The other inputs are only named, with the option defaults:
% the rest of the checks are in the gated section below, which can be
% skipped with FigNum=-1 or the MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS variable.
arguments
    storedSkeleton
    thisExpansion {fcn_VSkel_checkInput(thisExpansion,'1column_of_numbers',[1 1])}
    options.PruneLevels {fcn_VSkel_checkInput(options.PruneLevels,'positive_1column_of_integers',[1 1])} = 0
    options.ExpansionZeroCut = []   % The cut at which e = 0; [] for the final cut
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

        % Check the storedSkeleton input: the three fields of a stored skeleton
        if ~isstruct(storedSkeleton) || ~all(isfield(storedSkeleton, {'Cuts','Base','Direction'}))
            error('The storedSkeleton input must be a structure with the fields Cuts, Base and Direction, as given by fcn_VSkel_storeSkeleton.');
        end

        % Check the ExpansionZeroCut option: empty, or one number
        if ~isempty(options.ExpansionZeroCut)
            fcn_VSkel_checkInput(options.ExpansionZeroCut,'1column_of_numbers',[1 1]);
        end
    end
end

% The depths that still have area (the last ones may be finished points)
depthsWithArea = find(~cellfun(@isempty, storedSkeleton.Base));
lastDepthWithArea = max([depthsWithArea(:); 1]);

% PruneLevels may not remove the last stretch with area (a cheap check,
% kept in fast mode too: without it the stretch would not exist)
if options.PruneLevels > lastDepthWithArea - 1
    error('VSkel:shapeAtExpansionTooManyLevels', ['PruneLevels is %d, but this skeleton has only %d stretches with area, ' ...
        'so at most %d levels can be pruned.'], options.PruneLevels, lastDepthWithArea, lastDepthWithArea - 1);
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

% The cut to draw at: c = Z - e
finalCut = storedSkeleton.Cuts(end);
if isempty(options.ExpansionZeroCut)
    zeroCut = finalCut;
else
    zeroCut = options.ExpansionZeroCut;
end
thisCut = zeroCut - thisExpansion;
flagStopped = false;

% The stretch the pruned skeleton starts with: depth N+1
firstKeptDepth = options.PruneLevels + 1;
firstKeptCut = storedSkeleton.Cuts(firstKeptDepth);

if thisCut >= finalCut - 1E-9*max(1,finalCut)
    % Gone: at or past the final cut nothing with area is left
    outlinePoints = zeros(0,2);
elseif thisCut >= firstKeptCut
    % Where the pruned skeleton is the full one: read it exactly
    outlinePoints = fcn_VSkel_shapeAtCut(storedSkeleton, thisCut, FigNum=-1);
else
    % Further out than the pruned skeleton reaches: depth N+1's outline,
    % its vertices moved outward along their own unit-cut vectors, but not
    % past the first outward event of that outline
    baseOutline = storedSkeleton.Base{firstKeptDepth};
    directionOutline = storedSkeleton.Direction{firstKeptDepth};
    firstOutwardCut = fcn_VSkel_polytopeFirstOutwardCut([], Outline=baseOutline, Directions=directionOutline, ...
        StartCut=firstKeptCut, FigNum=-1);
    if thisCut < firstOutwardCut
        warning('VSkel:shapeAtExpansion:pastFirstOutwardEvent', ...
            ['The shape (pruned by %d levels) was to be grown to a cut of %.4g, past its first outward event (%.4g), ' ...
            'where its outline would start to cross itself: it stops growing at the event.'], ...
            options.PruneLevels, thisCut, firstOutwardCut);
        thisCut = firstOutwardCut;
        flagStopped = true;
    end
    outlinePoints = baseOutline + directionOutline*(thisCut - firstKeptCut);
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

    % The shape at cut 0 thin grey, the outline at this expansion thick blue
    startPoints = storedSkeleton.Base{1};
    if ~isempty(startPoints)
        plot(axesHandle, startPoints(:,1), startPoints(:,2), '-', 'Color', 0.6*[1 1 1], 'LineWidth', 1);
    end
    if ~isempty(outlinePoints)
        plot(axesHandle, outlinePoints(:,1), outlinePoints(:,2), '.-', 'Color', [0 0.25 0.6], 'LineWidth', 2, 'MarkerSize', 12);
    end
    title(axesHandle, sprintf('Grown from its seed by e = %g, pruned by %d levels', thisExpansion, options.PruneLevels), 'FontWeight','normal');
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

% (none: the first outward event is found by fcn_VSkel_polytopeFirstOutwardCut)
