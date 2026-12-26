function firstStep = fcn_VSkel_findFirstStep(loops, options)
% fcn_VSkel_findFirstStep
% Only the first step of a vertex skeleton: how every wall and every corner
% of a shape starts to move, and which corners point inward. No event is
% looked for, so it is quick: a millisecond or two at 100 corners, most of
% it spent on tidying the loops first (Clean=false skips that).
%
% It is all that is needed to start cutting a non-convex shape into convex
% pieces (fcn_VSkel_decomposeToConvex): each inward corner's direction is a
% natural cut.
%
% FORMAT:
%
%       firstStep = fcn_VSkel_findFirstStep(loops, (Clean=flagClean), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      input, in any order.
%
% INPUTS:
%
%      loops: the shape, as for fcn_VSkel_polytopeFindVertexSkeleton: a
%      closed loop (an (N+1)-by-2 matrix of xy points whose last row repeats
%      the first), or a cell array of closed loops, outer loops
%      counter-clockwise and holes clockwise.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      Clean: true (the default) tidies the loops first with
%      fcn_VSkel_polytopeCleanLoops, which warns when it has to clean up.
%      false skips this, for loops that have been through it already.
%
%      FigNum: a figure number to plot the walls and the corners' first moves
%      in. If empty (the default), no plot is made. If set to -1, skips the
%      check of loops and debugging, makes no plot, and runs as fast as it
%      can.
%
% OUTPUTS:
%
%      firstStep: a structure with one row per wall (W walls) in each field.
%      Each corner belongs to the wall that ENDS there.
%
%         Start, End     - W-by-2: the wall's two ends
%         Next           - W-by-1: the row of the wall that follows it
%         Length         - W-by-1
%         Direction      - W-by-2: unit vector from Start to End
%         Normal         - W-by-2: unit vector pointing into the shape
%         LoopNumber     - W-by-1: which loop of Loops the wall is in
%         CornerVelocity - W-by-2: how far, and which way, the corner at End
%                          moves for a cut of 1
%         IsInward       - W-by-1, true where the corner at End points
%                          inward (a reflex corner, over 180 degrees inside)
%
%      and, for the whole shape,
%
%         Loops          - the loops used, after any tidying (a cell array)
%         Size           - the larger of the shape's width and height
%
% DEPENDENCIES:
%
%      fcn_VSkel_polytopeCleanLoops
%
% EXAMPLES:
%
%       % The inward corners of a floor plan, and which way each one moves
%       loops = fcn_VSkel_loadTestShape('showcase floor plan');
%       firstStep = fcn_VSkel_findFirstStep(loops, FigNum=1);
%       inwardCorners = firstStep.End(firstStep.IsInward,:);
%
%       See the script:
%       script_test_fcn_VSkel_findFirstStep for a full test suite.
%
% This function was written on 2026_12_26 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write (VertexSkeleton W062, Q207), from the walls step of
%   % fcn_VSkel_shapeAtCutDirect, which now calls this

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - walls with different weights are not handled


% Declare the inputs. This block only names them and sets the option
% defaults; the checks are in the gated section below, which can be skipped
% with FigNum=-1 or the MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS variable.
arguments
    loops
    options.Clean = true   % false for loops that are clean already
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
        % Check the loops input: one loop, or a cell array of loops, each
        % with two columns
        loopsToCheck = loops;
        if ~iscell(loopsToCheck)
            loopsToCheck = {loopsToCheck};
        end
        if isempty(loopsToCheck) || ~all(cellfun(@(oneLoop) isnumeric(oneLoop) && size(oneLoop,2)==2 && size(oneLoop,1)>=2, loopsToCheck))
            error('VSkel:badInput','The loops input must be a closed loop of xy points (two columns), or a cell array of such loops.');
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

if options.Clean
    loops = fcn_VSkel_polytopeCleanLoops(loops, FigNum=-1);
end
if ~iscell(loops)
    loops = {loops};
end
loops = loops(:)';

% The walls of every loop, one after another. Points and lines have no walls
% that can move inward
flagHasArea = cellfun(@(oneLoop) size(oneLoop,1)>=4, loops);
loops = loops(flagHasArea);
Ncorners = cellfun(@(oneLoop) size(oneLoop,1)-1, loops);
Nwalls = sum(Ncorners);
wallStarts  = zeros(Nwalls,2);
wallEnds    = zeros(Nwalls,2);
nextWalls   = zeros(Nwalls,1);
loopNumbers = zeros(Nwalls,1);
Nbefore = 0;
for ith_loop = 1:numel(loops)
    rows = Nbefore + (1:Ncorners(ith_loop))';
    wallStarts(rows,:) = loops{ith_loop}(1:end-1,:);
    wallEnds(rows,:)   = loops{ith_loop}([2:end-1 1],:);
    nextWalls(rows)    = rows([2:end 1]);
    loopNumbers(rows)  = ith_loop;
    Nbefore = Nbefore + Ncorners(ith_loop);
end
firstStep.Start  = wallStarts;
firstStep.End    = wallEnds;
firstStep.Next   = nextWalls;
firstStep.Length = vecnorm(wallEnds - wallStarts,2,2);
firstStep.Direction = (wallEnds - wallStarts)./firstStep.Length;
firstStep.Normal    = [-firstStep.Direction(:,2) firstStep.Direction(:,1)]; % the inside is on the left
firstStep.LoopNumber = loopNumbers;

% The corner at the end of each wall. For a cut of 1 it moves to the point
% that is 1 away from both of its walls. It points inward where the next
% wall turns to the right
nextNormals    = firstStep.Normal(nextWalls,:);
nextDirections = firstStep.Direction(nextWalls,:);
firstStep.CornerVelocity = (firstStep.Normal + nextNormals)./(1 + sum(firstStep.Normal.*nextNormals,2));
turnSine = firstStep.Direction(:,1).*nextDirections(:,2) - firstStep.Direction(:,2).*nextDirections(:,1);
firstStep.IsInward = turnSine < -1E-12;

firstStep.Loops = loops;
if Nwalls==0
    firstStep.Size = 0;
else
    firstStep.Size = max(max(wallStarts,[],1) - min(wallStarts,[],1));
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

    % The walls dark; each corner's first move as an arrow, light gray at
    % outward corners and red at inward ones
    for ith_loop = 1:numel(loops)
        plot(axesHandle, loops{ith_loop}(:,1), loops{ith_loop}(:,2), '-', 'Color', 0.2*[1 1 1], 'LineWidth', 2, 'HandleVisibility', 'off');
    end
    arrowScale = 0.06*firstStep.Size;
    flagInward = firstStep.IsInward;
    moves = arrowScale*firstStep.CornerVelocity./max(1, 0.4*vecnorm(firstStep.CornerVelocity,2,2));
    quiver(axesHandle, wallEnds(~flagInward,1), wallEnds(~flagInward,2), moves(~flagInward,1), moves(~flagInward,2), 'off', ...
        'Color', 0.65*[1 1 1], 'LineWidth', 1.5, 'DisplayName', 'outward corners');
    quiver(axesHandle, wallEnds(flagInward,1), wallEnds(flagInward,2), moves(flagInward,1), moves(flagInward,2), 'off', ...
        'Color', [0.85 0.1 0.1], 'LineWidth', 2.5, 'DisplayName', 'inward corners');
    legend(axesHandle, 'Location', 'best');
    title(axesHandle, sprintf('First step: %d corners, %d of them inward', Nwalls, nnz(flagInward)), 'FontWeight','normal');
    xlabel(axesHandle, 'x');
    ylabel(axesHandle, 'y');
end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function
