function storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, options)
% fcn_VSkel_storeSkeleton
% Stores a vertex skeleton in a form that is fast to read: for each
% stretch of cut between two events (each depth of the skeleton), every
% loop of every piece is chained once into one list of points, with a NaN
% row between loops (Base), and beside each point its direction of travel
% for a cut of 1 (Direction, with 0 0 beside each NaN row). Which corners
% join which does not change within a stretch, so the shape at any cut c
% in that stretch is
%        Base + Direction*(c - the stretch's first cut)
% which is one multiply-add (fcn_VSkel_shapeAtCut does this). This is the
% form a robot could be handed with its map.
%
% FORMAT:
%
%       storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, (FigNum=figNum))
%
%      The optional input is given as a Name=Value pair after the required
%      inputs.
%
% INPUTS:
%
%      cut_distance: an M-by-1 array, the cut at which each depth of the
%      skeleton starts, as given by fcn_VSkel_polytopeFindVertexSkeleton.
%
%      vertexSkeleton: the skeleton, one entry per depth, each with the
%      pieces vertexSkeleton(depth).polytope(k) and their fields Vertices,
%      Faces and vector_direction_of_unit_cut, as given by
%      fcn_VSkel_polytopeFindVertexSkeleton.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot the outline at the start of every
%      stretch. If empty (the default), no plot is made. If set to -1,
%      skips the vertexSkeleton check and debugging, makes no plot, and runs
%      as fast as it can. The check of cut_distance always runs (in the
%      arguments block).
%
% OUTPUTS:
%
%      storedSkeleton: a structure with the fields
%         Cuts: the same as cut_distance
%         Base: a 1-by-M cell array, one entry per depth: the corners of
%            every loop at the start of that stretch, each loop closed (its
%            first point repeated at its end), with a NaN row after each
%            loop; zeros(0,2) if no piece at that depth has edges
%         Direction: a 1-by-M cell array, the same size as Base: beside
%            each point its direction of travel for a cut of 1, and 0 0
%            beside each NaN row
%      A finished point (a piece with no edges) has no outline and is left
%      out.
%
% DEPENDENCIES:
%
%      fcn_VSkel_checkInput
%      fcn_VSkel_polytopeLoopsFromFaces
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_VSkel_storeSkeleton for a full test suite.
%
% This function was written on 2026_12_15 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write, moved out of demo 8 (script_demo_VSkel_methods), VertexSkeleton W032, Q102 A
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - cut_distance is checked in the arguments block by fcn_VSkel_checkInput
%   % (always), not by DebugTools; the library needs no other repo
%   % (VertexSkeleton W041, D053)

% TO-DO:
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


% Declare the inputs. cut_distance is checked here, every call (about a
% microsecond). The other inputs are only named, with the option defaults:
% the rest of the checks are in the gated section below, which can be
% skipped with FigNum=-1 or the MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS variable.
arguments
    cut_distance {fcn_VSkel_checkInput(cut_distance,'1column_of_numbers')}
    vertexSkeleton
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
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

        % (cut_distance is checked by the arguments block above)

        % Check the vertexSkeleton input: one entry per cut, each with pieces
        if ~isstruct(vertexSkeleton) || ~isfield(vertexSkeleton,'polytope') || numel(vertexSkeleton)~=numel(cut_distance)
            error('The vertexSkeleton input must be a structure array with the field polytope, one entry per row of cut_distance (%.0f).', numel(cut_distance));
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

Ndepths = numel(cut_distance);
storedSkeleton.Cuts = cut_distance;
storedSkeleton.Base = cell(1, Ndepths);
storedSkeleton.Direction = cell(1, Ndepths);
for ith_depth = 1:Ndepths
    basePoints = zeros(0,2);
    directions = zeros(0,2);
    depthPieces = vertexSkeleton(ith_depth).polytope;
    for ith_piece = 1:numel(depthPieces)
        thisPiece = depthPieces(ith_piece);
        if isempty(thisPiece.Faces)
            continue % a finished point: no outline
        end
        % Chain the edges into loops by corner number: the loop function
        % walks the edges only, so corner numbers stand in for the corners
        Ncorners = size(thisPiece.Vertices,1);
        numberLoops = fcn_VSkel_polytopeLoopsFromFaces([(1:Ncorners)' (1:Ncorners)'], thisPiece.Faces, FigNum=-1);
        for ith_loop = 1:numel(numberLoops)
            cornerNumbers = numberLoops{ith_loop}(:,1);
            basePoints = [basePoints; thisPiece.Vertices(cornerNumbers,:); NaN NaN]; %#ok<AGROW>
            directions = [directions; thisPiece.vector_direction_of_unit_cut(cornerNumbers,:); 0 0]; %#ok<AGROW>
        end
    end
    storedSkeleton.Base{ith_depth} = basePoints;
    storedSkeleton.Direction{ith_depth} = directions;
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

    % The outline at the start of every stretch, one colour per depth
    depthColors = parula(max(Ndepths,2));
    for ith_depth = 1:Ndepths
        basePoints = storedSkeleton.Base{ith_depth};
        if isempty(basePoints)
            continue
        end
        plot(axesHandle, basePoints(:,1), basePoints(:,2), '.-', 'Color', depthColors(ith_depth,:), 'LineWidth', 1.5, 'MarkerSize', 10);
    end
    title(axesHandle, 'Stored skeleton: the outline at the start of each stretch', 'FontWeight','normal');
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

% (none)
