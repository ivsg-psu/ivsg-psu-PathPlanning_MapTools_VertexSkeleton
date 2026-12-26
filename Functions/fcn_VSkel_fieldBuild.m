function field = fcn_VSkel_fieldBuild(loopsList, options)
% fcn_VSkel_fieldBuild
% Builds a field of shapes: a set of separate shapes (its members), each
% with its own vertex skeleton. Each member's skeleton is found once here,
% and everything later calls need is kept with it, so that drawing the
% field at any cut or expansion (fcn_VSkel_fieldAtValue) is quick.
%
% FORMAT:
%
%       field = fcn_VSkel_fieldBuild(loopsList, (Names=names), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      input.
%
% INPUTS:
%
%      loopsList: a cell array with one entry per member. Each entry is a
%      shape in a form fcn_VSkel_polytopeFindVertexSkeleton takes: an
%      (m+1)-by-2 matrix of xy points with its first point repeated at the
%      end, or a cell array of such loops (the outer loop counter-clockwise,
%      then any holes clockwise).
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      Names: a cell array or string array of names, one per member. If
%      empty (the default), the members are named "member 1", "member 2",
%      and so on.
%
%      FigNum: a figure number to plot the field in: each member's
%      outline filled, its seed as dots, and its name. If empty (the
%      default), no plot is made. If set to -1, skips the input checks
%      below and debugging, makes no plot, and runs as fast as it can. The
%      check that loopsList is a non-empty cell array always runs (in the
%      arguments block).
%
% OUTPUTS:
%
%      field: an N-by-1 structure array, one entry per member, with the
%      fields
%         Name: the member's name (a character array)
%         Loops: the member's shape as given in loopsList
%         Cuts: the cut at which each depth of its skeleton starts
%            (cut_distance of fcn_VSkel_polytopeFindVertexSkeleton)
%         Skeleton: its skeleton (vertexSkeleton of the same function)
%         Stored: its skeleton stored for fast reading
%            (fcn_VSkel_storeSkeleton)
%         FinalCut: its last event, Cuts(end): past this cut the member
%            is gone
%         Outward: how it grows past its original outline, from the skeleton
%            of the open space around it (fcn_VSkel_openSpaceSkeleton), for a
%            growth of up to its own size; fcn_VSkel_fieldAtValue extends it
%            when more is asked for
%         Seed: what is left of it at its final cut, the points and line
%            segments the expansion grows from: a P-by-2 matrix of xy
%            points, each point or closed loop followed by a NaN row, as
%            fcn_VSkel_shapeAtCut gives its outlines
%
% DEPENDENCIES:
%
%      fcn_VSkel_polytopeFindVertexSkeleton
%      fcn_VSkel_storeSkeleton
%      fcn_VSkel_openSpaceSkeleton
%      fcn_VSkel_polytopeLoopsFromFaces
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_VSkel_fieldBuild for a full test suite.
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
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the field Outward replaces FirstOutwardCut: members grow through the open
%   % space around them and no longer stop (Q189 A)

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
% - 2D only, as the rest of the library


% Declare the inputs. loopsList is checked here, every call: it must be a
% non-empty cell array. The rest of the checks are in the gated section
% below, which can be skipped with FigNum=-1 or the
% MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS variable.
arguments
    loopsList {mustBeA(loopsList,'cell'), mustBeNonempty}
    options.Names = []     % One name per member; [] for "member 1", "member 2", ...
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

Nmembers = numel(loopsList);

if 0==flag_max_speed
    if flag_check_inputs
        % The number of inputs and the option names are checked by the
        % arguments block above

        % Check each member: a matrix of xy points, or a cell array of
        % them (fcn_VSkel_polytopeFindVertexSkeleton checks the loops
        % themselves)
        for ith_member = 1:Nmembers
            thisShape = loopsList{ith_member};
            if iscell(thisShape)
                flagGood = ~isempty(thisShape) && all(cellfun(@(thisLoop) isnumeric(thisLoop) && size(thisLoop,2)==2, thisShape));
            else
                flagGood = isnumeric(thisShape) && size(thisShape,2)==2;
            end
            if ~flagGood
                error('VSkel:fieldBuildBadMember', ['Member %d of loopsList must be an N-by-2 matrix of xy points, ' ...
                    'or a cell array of such loops.'], ith_member);
            end
        end

        % Check the Names option: one name per member
        if ~isempty(options.Names) && numel(cellstr(options.Names))~=Nmembers
            error('VSkel:fieldBuildBadNames', 'The Names option must give one name per member (%d names for %d members).', ...
                numel(cellstr(options.Names)), Nmembers);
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

% The members' names
if isempty(options.Names)
    memberNames = compose('member %d', (1:Nmembers)');
else
    memberNames = cellstr(options.Names);
end

% One entry per member, filled in the loop below
field = repmat(struct('Name','', 'Loops',[], 'Cuts',[], 'Skeleton',[], 'Stored',[], ...
    'FinalCut',[], 'Outward',[], 'Seed',[]), Nmembers, 1);

for ith_member = 1:Nmembers
    % The member's skeleton, found once, and stored for fast reading
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loopsList{ith_member}, FigNum=-1);

    field(ith_member).Name            = char(memberNames{ith_member});
    field(ith_member).Loops           = loopsList{ith_member};
    field(ith_member).Cuts            = cut_distance;
    field(ith_member).Skeleton        = vertexSkeleton;
    field(ith_member).Stored          = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
    field(ith_member).FinalCut        = cut_distance(end);
    field(ith_member).Outward         = fcn_VSkel_openSpaceSkeleton(fcn_INTERNAL_loopsOfOutline(field(ith_member).Stored.Base{1}), FigNum=-1);
    field(ith_member).Seed            = fcn_INTERNAL_seedPoints(vertexSkeleton(end).polytope);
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

    for ith_member = 1:Nmembers
        % The member's outline at cut 0 (filled, holes left open), its
        % seed as dots, and its name at the middle of its corners
        startPoints = field(ith_member).Stored.Base{1};
        if ~isempty(startPoints)
            warningState = warning('off','MATLAB:polyshape:repairedBySimplify');
            plot(axesHandle, polyshape(startPoints(:,1), startPoints(:,2)), 'FaceColor', [0.7 0.82 0.95], 'EdgeColor', [0 0.25 0.6]);
            warning(warningState);
        end
        seedPoints = field(ith_member).Seed;
        if ~isempty(seedPoints)
            plot(axesHandle, seedPoints(:,1), seedPoints(:,2), '.-', 'Color', [0.8 0.1 0.1], 'LineWidth', 2, 'MarkerSize', 16);
        end
        middlePoint = mean(startPoints(~isnan(startPoints(:,1)),:), 1);
        text(axesHandle, middlePoint(1), middlePoint(2), field(ith_member).Name, ...
            'HorizontalAlignment','center', 'VerticalAlignment','bottom', 'Interpreter','none');
    end
    title(axesHandle, sprintf('A field of %d shapes (blue) and their seeds (red)', Nmembers), 'FontWeight','normal');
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

%% fcn_INTERNAL_loopsOfOutline
function loops = fcn_INTERNAL_loopsOfOutline(outlinePoints)
% The closed loops of an outline that has a NaN row after each loop
loopBreaks = [0; find(isnan(outlinePoints(:,1)))];
loops = cell(numel(loopBreaks)-1,1);
for ith_loop = 1:numel(loops)
    loops{ith_loop} = outlinePoints(loopBreaks(ith_loop)+1:loopBreaks(ith_loop+1)-1,:);
end
end % Ends fcn_INTERNAL_loopsOfOutline

%% fcn_INTERNAL_seedPoints
function seedPoints = fcn_INTERNAL_seedPoints(lastPieces)
% What is left of a shape at its final cut: the pieces of the skeleton's
% last depth. A finished piece (no edges) gives its point(s), each
% followed by a NaN row; a piece with edges (a line segment) gives each of
% its loops, closed, followed by a NaN row. Repeated points are kept once.
seedPoints = zeros(0,2);
for ith_piece = 1:numel(lastPieces)
    thisPiece = lastPieces(ith_piece);
    if isempty(thisPiece.Faces)
        piecePoints = uniquetol(thisPiece.Vertices, 1E-9, 'ByRows', true, 'DataScale', max(1,max(abs(thisPiece.Vertices(:)))));
        for ith_point = 1:size(piecePoints,1)
            seedPoints = [seedPoints; piecePoints(ith_point,:); nan nan]; %#ok<AGROW>
        end
    else
        pieceLoops = fcn_VSkel_polytopeLoopsFromFaces(thisPiece.Vertices, thisPiece.Faces, FigNum=-1);
        for ith_loop = 1:numel(pieceLoops)
            seedPoints = [seedPoints; pieceLoops{ith_loop}; nan nan]; %#ok<AGROW>
        end
    end
end
end % Ends fcn_INTERNAL_seedPoints
