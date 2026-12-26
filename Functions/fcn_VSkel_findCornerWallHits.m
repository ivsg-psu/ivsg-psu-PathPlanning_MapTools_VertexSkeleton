function hitCuts = fcn_VSkel_findCornerWallHits(corners, walls, shapeSize, options)
% fcn_VSkel_findCornerWallHits
% Finds the cut at which each corner of a shape lands on each wall, as all
% walls move inward at the same speed. Every corner is tested against every
% wall at once (no loop), which is what makes large shapes fast.
%
% At a cut r a corner is at p + r*v (p where it starts, v its cut vector:
% how far it moves for a cut of 1), and a wall has moved inward by r. They
% meet when the corner is a distance r from where the wall started:
%     (p - a).n + r*(v.n) = r,  so  r = (p - a).n/(1 - v.n)
% with a a point on the wall and n its inward normal. It counts as a hit only
% if the corner is then between the two ends of the wall, which move too.
%
% FORMAT:
%
%       hitCuts = fcn_VSkel_findCornerWallHits(corners, walls, shapeSize, (FigNum=figNum))
%
%      The optional input is given as a Name=Value pair after the required
%      inputs.
%
% INPUTS:
%
%      corners: a structure with one row per corner in each field
%         points: N-by-2, where each corner starts
%         cutVectors: N-by-2, how far each corner moves for a cut of 1, as
%            given by fcn_VSkel_polytopeFindUnitDirectionVectors
%
%      walls: a structure with one row per wall in each field
%         startPoints, endPoints: M-by-2, the wall's two ends
%         normals: M-by-2, the wall's unit normal, pointing inward
%         cutDirectionsStart, cutDirectionsEnd: M-by-2, the cut vectors of
%            the corners at its two ends
%         maxCuts: M-by-1, the cut at which the wall shrinks to nothing, as
%            given by fcn_VSkel_polytopeFindMaxEdgeCut (inf if never)
%
%      shapeSize: the size of the whole starting shape (the largest extent
%      of its vertices), which sets the tolerances
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot the walls, and where each corner makes
%      its first hit. If empty (the default), no plot is made. If set to -1,
%      skips input checking and debugging, makes no plot, and runs as fast as
%      it can.
%
% OUTPUTS:
%
%      hitCuts: an N-by-M matrix, the cut at which corner i lands on wall j,
%      or NaN if it never does. A corner's own two walls are not left out:
%      the caller must ignore them.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_VSkel_findCornerWallHits for a full test suite.
%
% This function was written on 2026_12_26 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write: the test inside fcn_VSkel_polytopeFindEnclosedSpheres, which
%   % took one corner and one wall at a time, for all pairs at once, with the
%   % same formulas and tolerances (VertexSkeleton W054, Q206 B)
% - a corner far from a wall that has just shrunk to nothing no longer
%   % counts as landing on it (VertexSkeleton B040)

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


% Declare the inputs. This block only names the inputs and sets the option
% default, since this function is called at every event of a skeleton; the
% checks are in the gated section below, which can be skipped with FigNum=-1
% or the MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS variable.
arguments
    corners
    walls
    shapeSize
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

        % Check that both structures have their fields, with matching rows
        fcn_INTERNAL_checkRows(corners, 'corners', {'points','cutVectors'}, [2 2]);
        fcn_INTERNAL_checkRows(walls, 'walls', ...
            {'startPoints','endPoints','normals','cutDirectionsStart','cutDirectionsEnd','maxCuts'}, [2 2 2 2 2 1]);

        % Check the shapeSize input
        if ~isnumeric(shapeSize) || ~isscalar(shapeSize) || ~(shapeSize>0)
            error('VSkel:badInput','The shapeSize input must be one number above 0.');
        end
    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed) && ~isempty(options.FigNum)
    figNum = options.FigNum;
    flag_do_plots = 1;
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

% How far each corner, and each wall's faster end, moves for a cut of 1
cornerSpeeds = sum(corners.cutVectors.^2,2).^0.5;
wallSpeeds   = max(sum(walls.cutDirectionsStart.^2,2).^0.5, sum(walls.cutDirectionsEnd.^2,2).^0.5);

% The cut at which each corner is as far from each wall's line as the wall
% has moved: corners down the rows, walls along the columns. If a corner and
% a wall move alike, they never meet.
normalsX = walls.normals(:,1)';
normalsY = walls.normals(:,2)';
denominators = 1 - (corners.cutVectors(:,1).*normalsX + corners.cutVectors(:,2).*normalsY);
hitCuts = ((corners.points(:,1) - walls.startPoints(:,1)').*normalsX + ...
    (corners.points(:,2) - walls.startPoints(:,2)').*normalsY)./denominators;
hitCuts(abs(denominators)<1E-14*cornerSpeeds) = nan;

% Not a hit if the wall is gone by then, or if it is at or before a cut of 0
hitCuts(hitCuts>(walls.maxCuts'+1E-12*shapeSize) | hitCuts<=1E-12*shapeSize) = nan;

% For the pairs left: is the corner between the wall's two ends at that cut?
pairsToCheck = find(~isnan(hitCuts));
if ~isempty(pairsToCheck)
    [cornerNumbers, wallNumbers] = ind2sub(size(hitCuts), pairsToCheck);
    cornerNumbers = cornerNumbers(:);
    wallNumbers = wallNumbers(:);
    theseCuts = hitCuts(pairsToCheck);
    theseCuts = theseCuts(:);
    cornersThen    = corners.points(cornerNumbers,:) + corners.cutVectors(cornerNumbers,:).*theseCuts;
    wallStartsThen = walls.startPoints(wallNumbers,:) + theseCuts.*walls.cutDirectionsStart(wallNumbers,:);
    wallEndsThen   = walls.endPoints(wallNumbers,:)   + theseCuts.*walls.cutDirectionsEnd(wallNumbers,:);

    % A corner is on the wall within 1e-10 of the shape's size. A corner
    % between two almost opposite walls moves very fast, and its place is
    % known only to rounding times its speed, so the tolerance grows with
    % the speed (VertexSkeleton B037)
    fastestSpeeds = max(cornerSpeeds(cornerNumbers), wallSpeeds(wallNumbers));
    onWallTolerances = shapeSize*max(1E-10, 8*eps*fastestSpeeds);

    wallVectors = wallEndsThen - wallStartsThen;
    wallLengths = sum(wallVectors.^2,2).^0.5;
    unitVectors = wallVectors./wallLengths;
    % A wall shrunk to exactly nothing has no direction: it is a point, and
    % any direction will do for asking whether the corner is at that point.
    % (Dividing by its length, 0, gave NaN, and then every corner, however far
    % away, counted as on it; VertexSkeleton B040)
    unitVectors(wallLengths==0,1) = 1;
    unitVectors(wallLengths==0,2) = 0;
    fromStart   = cornersThen - wallStartsThen;
    alongWall   = unitVectors(:,1).*fromStart(:,1) + unitVectors(:,2).*fromStart(:,2);
    offWall     = -unitVectors(:,2).*fromStart(:,1) + unitVectors(:,1).*fromStart(:,2);
    flagMissed  = alongWall<(0-onWallTolerances) | alongWall>(wallLengths+onWallTolerances) | ...
        offWall<(0-onWallTolerances) | offWall>(0+onWallTolerances);
    hitCuts(pairsToCheck(flagMissed)) = nan;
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

    % The walls, then each corner's path to its first hit
    plot(axesHandle, [walls.startPoints(:,1) walls.endPoints(:,1)]', [walls.startPoints(:,2) walls.endPoints(:,2)]', ...
        'k-', 'LineWidth', 1.5);
    firstHits = min(hitCuts,[],2);
    placesThen = corners.points + corners.cutVectors.*firstHits;
    plot(axesHandle, [corners.points(:,1) placesThen(:,1)]', [corners.points(:,2) placesThen(:,2)]', '-', 'Color', [0.9 0.4 0.1]);
    plot(axesHandle, placesThen(:,1), placesThen(:,2), '.', 'Color', [0.8 0.1 0.1], 'MarkerSize', 15);
    title(axesHandle, 'Each corner''s path to its first hit on a wall', 'FontWeight','normal');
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

%% fcn_INTERNAL_checkRows
function fcn_INTERNAL_checkRows(inputStructure, inputName, fieldNames, Ncolumns)
% Stops with an error unless inputStructure has every field in fieldNames,
% each a numeric matrix with its number of columns, all with as many rows
if ~isstruct(inputStructure) || ~isscalar(inputStructure) || ~all(isfield(inputStructure, fieldNames))
    error('VSkel:badInput','The %s input must be one structure with the fields: %s.', inputName, strjoin(fieldNames, ', '));
end
Nrows = size(inputStructure.(fieldNames{1}),1);
for ith_field = 1:numel(fieldNames)
    thisField = inputStructure.(fieldNames{ith_field});
    if ~isnumeric(thisField) || size(thisField,1)~=Nrows || size(thisField,2)~=Ncolumns(ith_field)
        error('VSkel:badInput','The field %s.%s must be a numeric matrix of %.0f rows and %.0f columns.', ...
            inputName, fieldNames{ith_field}, Nrows, Ncolumns(ith_field));
    end
end
end % Ends fcn_INTERNAL_checkRows
