function outlinePoints = fcn_VSkel_movingCornersAtCut(movingCorners, thisCut, options)
% fcn_VSkel_movingCornersAtCut
% The outline of the shape at the cut thisCut, straight from the list of
% moving corners (fcn_VSkel_movingCornersFromLoops): the corners that are there
% at this cut are moved to it, and joined up along their lines. The
% depth-by-depth structure is never made, so this works for shapes far too
% large for it.
%
% For many cuts of a shape small enough for the structure, storing it once is
% faster (fcn_VSkel_storeSkeleton and fcn_VSkel_shapeAtCut).
%
% METHOD:
%
%      Along each line that has walls on it, the corners in order are the
%      start of a wall, its end, the start of the next wall, its end, and so
%      on. That gives, for every corner, the one that follows it.
%
% FORMAT:
%
%       outlinePoints = fcn_VSkel_movingCornersAtCut(movingCorners, thisCut, (FigNum=figNum))
%
%      The optional input is given as a Name=Value pair after the required
%      inputs.
%
% INPUTS:
%
%      movingCorners: the output of fcn_VSkel_movingCornersFromLoops.
%
%      thisCut: one number, 0 or more: how far every wall has moved inward.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot the outline in. If empty (the
%      default), no plot is made. If set to -1, skips the check of
%      movingCorners and debugging, makes no plot, and runs as fast as it can.
%      The check of thisCut always runs (in the arguments block).
%
% OUTPUTS:
%
%      outlinePoints: a P-by-2 matrix of xy points, in the form of
%      fcn_VSkel_shapeAtCut: each loop of the shape at the cut, closed (its
%      first point repeated at its end), with a NaN row after each loop.
%      Outer loops run counter-clockwise, holes clockwise. A line segment
%      left by two parallel walls is a loop there and back. Where nothing is
%      left, zeros(0,2).
%
% DEPENDENCIES:
%
%      fcn_VSkel_checkInput
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_VSkel_movingCornersAtCut for a full test suite.
%
% This function was written on 2026_12_27 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write (VertexSkeleton W068, Q224)

% TO-DO:
%
% (none)


% Declare the inputs. thisCut is checked here, every call; the other check is
% in the gated section below
arguments
    movingCorners
    thisCut {fcn_VSkel_checkInput(thisCut,'1column_of_numbers',[1 1])}
    options.FigNum = []   % Figure to plot in; [] for none, -1 for fast mode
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
        % Check the movingCorners input: what fcn_VSkel_movingCornersFromLoops gives
        if ~isstruct(movingCorners) || ~isscalar(movingCorners) || ~all(isfield(movingCorners, {'Start','StartCut','EndCut','Direction','Lines','OnStraightWall','Line','Segment'}))
            error('VSkel:badInput','The movingCorners input must be the structure that fcn_VSkel_movingCornersFromLoops gives.');
        end
    end
end

% A negative cut is always an error: the list says nothing about growing
if thisCut < 0
    error('VSkel:movingCorners:negativeCut', ['fcn_VSkel_movingCornersAtCut was given a negative cut (%g). The list of moving corners only ' ...
        'shrinks a shape (cuts of 0 or more).'], thisCut);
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

tolerance = 1E-9*movingCorners.Size;

% The corners that are there from this cut on; not the places on a straight
% wall, which are no corners of the outline
isThere = movingCorners.StartCut <= thisCut + tolerance & movingCorners.EndCut > thisCut + tolerance & ~movingCorners.OnStraightWall;
corners = find(isThere);
Ncorners = numel(corners);
places = movingCorners.Start(corners,:) + movingCorners.Direction(corners,:).*(thisCut - movingCorners.StartCut(corners));
loopsFound = cell(0,1);

if Ncorners>0
    % Exactly at an event two corners can be at one place, so their order
    % along a line is taken halfway to the next event
    laterStarts = movingCorners.StartCut(movingCorners.StartCut > thisCut + tolerance);
    nextCut = min([movingCorners.EndCut(corners); laterStarts]);
    laterPlaces = places + movingCorners.Direction(corners,:)*(0.5*(nextCut - thisCut));

    % Each corner is on two lines. Along a line: start, end, start, end...
    linesOfCorners = reshape(movingCorners.Lines(corners,:),[],1);
    cornerNumbers  = [1:Ncorners 1:Ncorners]';
    alongLine = sum(laterPlaces(cornerNumbers,:).*movingCorners.Line.Direction(linesOfCorners,:),2);
    [sortedRows, order] = sortrows([linesOfCorners alongLine]);
    cornerNumbers = cornerNumbers(order);
    if any(sortedRows(1:2:end,1) ~= sortedRows(2:2:end,1))
        error('VSkel:movingCorners:notPaired', ['At a cut of %g the corners do not pair up into walls. Rounding can cause this on ' ...
            'almost symmetric shapes; fcn_VSkel_polytopeFindVertexSkeleton checks and repairs its own result.'], thisCut);
    end
    nextCorner = zeros(Ncorners,1);
    nextCorner(cornerNumbers(1:2:end)) = cornerNumbers(2:2:end);

    % Follow the walls round, loop by loop
    isLeft = true(Ncorners,1);
    for ith_corner = 1:Ncorners
        if isLeft(ith_corner)
            thisLoop = zeros(Ncorners,1);
            Nfound = 0;
            thisCorner = ith_corner;
            while isLeft(thisCorner)
                Nfound = Nfound + 1;
                thisLoop(Nfound) = thisCorner;
                isLeft(thisCorner) = false;
                thisCorner = nextCorner(thisCorner);
            end
            loopsFound{end+1,1} = [places(thisLoop([1:Nfound 1]),:); nan nan]; %#ok<AGROW>
        end
    end
end

% The segments that are there: each shrinks from both ends to its middle
segments = movingCorners.Segment;
for ith_segment = find(segments.StartCut <= thisCut + tolerance & segments.EndCut > thisCut + tolerance)'
    shareLeft = (segments.EndCut(ith_segment) - thisCut)/(segments.EndCut(ith_segment) - segments.StartCut(ith_segment));
    middle = 0.5*(segments.Start(ith_segment,:) + segments.End(ith_segment,:));
    oneEnd = middle + shareLeft*(segments.Start(ith_segment,:) - middle);
    loopsFound{end+1,1} = [oneEnd; 2*middle - oneEnd; oneEnd; nan nan]; %#ok<AGROW>
end
outlinePoints = vertcat(zeros(0,2), loopsFound{:});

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

    % The shape itself gray, the outline at this cut thick blue
    for ith_loop = 1:numel(movingCorners.Loops)
        plot(axesHandle, movingCorners.Loops{ith_loop}(:,1), movingCorners.Loops{ith_loop}(:,2), '-', 'Color', 0.6*[1 1 1], 'LineWidth', 1);
    end
    if ~isempty(outlinePoints)
        plot(axesHandle, outlinePoints(:,1), outlinePoints(:,2), '-', 'Color', [0 0.25 0.6], 'LineWidth', 2);
    end
    title(axesHandle, sprintf('Shape at a cut of %g', thisCut), 'FontWeight','normal');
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
