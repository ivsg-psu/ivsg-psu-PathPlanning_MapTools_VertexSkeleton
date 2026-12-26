function [outlinePoints, thisCut, flagStopped] = fcn_VSkel_shapeAtExpansion(storedSkeleton, thisExpansion, options)
% fcn_VSkel_shapeAtExpansion
% The outline of one shape grown from its seed by the expansion e, read
% from a skeleton stored by fcn_VSkel_storeSkeleton. The shape is drawn at
% the cut c = Z - e, where Z is the cut at which e = 0 (the skeleton's
% final cut, unless ExpansionZeroCut is given).
%
% (To prune whole branches of the skeleton instead, use
% fcn_VSkel_shapeFromPrunedSkeleton; to grow a shape outward without a stop,
% use fcn_VSkel_openSpaceSkeleton.)
%
% With PruneDepths = N, the skeleton is first pruned by depth (Sean's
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
%           (PruneDepths=pruneDepths), (ExpansionZeroCut=expansionZeroCut), (FigNum=figNum))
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
%      PruneDepths: how many depths to prune, a whole number 0 or more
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
%      (thisExpansion is one number; PruneDepths is a whole number 0 or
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
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - its rule for the first outward event moved to
%   % fcn_VSkel_polytopeFirstOutwardCut, which it now calls (Q176 A)
% - the option PruneLevels is now called PruneDepths: it removes stretches of
%   % cut, not whole branches. Pruning whole branches ("levels", as in
%   % fcn_VSkel_pruneVertexSkeleton) is fcn_VSkel_shapeFromPrunedSkeleton
%   % (Q190)

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
% - 2D only, as the rest of the library


% Declare the inputs. thisExpansion and PruneDepths are checked here,
% every call. The other inputs are only named, with the option defaults:
% the rest of the checks are in the gated section below, which can be
% skipped with FigNum=-1 or the MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS variable.
arguments
    storedSkeleton
    thisExpansion {fcn_VSkel_checkInput(thisExpansion,'1column_of_numbers',[1 1])}
    options.PruneDepths {fcn_VSkel_checkInput(options.PruneDepths,'positive_1column_of_integers',[1 1])} = 0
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

% PruneDepths may not remove the last stretch with area (a cheap check,
% kept in fast mode too: without it the stretch would not exist)
if options.PruneDepths > lastDepthWithArea - 1
    error('VSkel:shapeAtExpansionTooManyLevels', ['PruneDepths is %d, but this skeleton has only %d stretches with area, ' ...
        'so at most %d levels can be pruned.'], options.PruneDepths, lastDepthWithArea, lastDepthWithArea - 1);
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
firstKeptDepth = options.PruneDepths + 1;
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
    firstOutwardCut = fcn_INTERNAL_firstOutwardCut(baseOutline, directionOutline, firstKeptCut);
    if thisCut < firstOutwardCut
        warning('VSkel:shapeAtExpansion:pastFirstOutwardEvent', ...
            ['The shape (pruned by %d levels) was to be grown to a cut of %.4g, past its first outward event (%.4g), ' ...
            'where its outline would start to cross itself: it stops growing at the event.'], ...
            options.PruneDepths, thisCut, firstOutwardCut);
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
    title(axesHandle, sprintf('Grown from its seed by e = %g, pruned by %d levels', thisExpansion, options.PruneDepths), 'FontWeight','normal');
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

%% fcn_INTERNAL_firstOutwardCut
function firstOutwardCut = fcn_INTERNAL_firstOutwardCut(baseOutline, directionOutline, startCut)
% The cut, below startCut, at which the outline first starts to cross
% itself as its vertices move outward (cut decreasing); -Inf if it never
% does. The rule is fcn_VSkel_polytopeFirstOutwardCut's (one shared rule,
% Q176 A): each loop of the outline is given to it as one piece whose cut
% starts at 0 where this outline is at startCut. Separate loops (pieces)
% growing into each other are not counted: the pieces overlap, and their
% union is the shape.
loopBreaks = [0; find(isnan(baseOutline(:,1))); size(baseOutline,1)+1];
pieces = struct('Vertices',{},'Faces',{},'vector_direction_of_unit_cut',{});
for ith_loop = 1:numel(loopBreaks)-1
    loopRows = loopBreaks(ith_loop)+1:loopBreaks(ith_loop+1)-1;
    Nwalls = numel(loopRows) - 1;   % the loop is closed: its first point repeated at its end
    if Nwalls < 3
        continue
    end
    pieces(end+1).Vertices = baseOutline(loopRows(1:Nwalls),:); %#ok<AGROW>
    pieces(end).Faces = [(1:Nwalls)' [2:Nwalls 1]'];
    pieces(end).vector_direction_of_unit_cut = directionOutline(loopRows(1:Nwalls),:);
end
if isempty(pieces)
    firstOutwardCut = -Inf;
else
    firstOutwardCut = startCut + fcn_VSkel_polytopeFirstOutwardCut(struct('polytope',pieces), FigNum=-1);
end
end % Ends fcn_INTERNAL_firstOutwardCut
