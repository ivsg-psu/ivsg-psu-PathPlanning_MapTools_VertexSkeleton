function outlinePoints = fcn_VSkel_shapeAtCut(storedSkeleton, thisCut, options)
% fcn_VSkel_shapeAtCut
% The outline of the shape at the cut thisCut, read from a skeleton
% stored by fcn_VSkel_storeSkeleton: it finds the stretch (depth) the cut
% is in, the last one that starts at or before the cut, then does one
% multiply-add:
%        outlinePoints = Base + Direction*(thisCut - the stretch's first cut)
% The result is closed loops with a NaN row between them, as MATLAB's plot
% and fill take them.
%
% FORMAT:
%
%       outlinePoints = fcn_VSkel_shapeAtCut(storedSkeleton, thisCut, (FigNum=figNum))
%
%      The optional input is given as a Name=Value pair after the required
%      inputs.
%
% INPUTS:
%
%      storedSkeleton: a stored skeleton, as given by fcn_VSkel_storeSkeleton
%      (fields Cuts, Base, Direction).
%
%      thisCut: one number, 0 or more: how far every edge has moved
%      inward. A negative cut (growing the shape outward) is an error: that
%      is the job of fcn_VSkel_polytopeFirstOutwardCut, not of the
%      skeleton. This check is made even with FigNum=-1, since without it
%      no stretch would be found.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot the outline in. If empty (the
%      default), no plot is made. If set to -1, skips the storedSkeleton
%      check and debugging, makes no plot, and runs as fast as it can. The
%      check of thisCut always runs (in the arguments block).
%
% OUTPUTS:
%
%      outlinePoints: a P-by-2 matrix of xy points: each loop of the shape
%      at the cut, closed (its first point repeated at its end), with a
%      NaN row after each loop. Finished points are left out. A cut at or
%      past the last entry of storedSkeleton.Cuts gives the last stretch's
%      result: in a skeleton from fcn_VSkel_polytopeFindVertexSkeleton
%      every piece has become a point by then, so the result is empty,
%      zeros(0,2). (Directions are not followed past the last stretch.)
%
% DEPENDENCIES:
%
%      fcn_VSkel_checkInput
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_VSkel_shapeAtCut for a full test suite.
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
% - thisCut is checked in the arguments block by fcn_VSkel_checkInput
%   % (always), not by DebugTools; the library needs no other repo
%   % (VertexSkeleton W041, D053)

% TO-DO:
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


% Declare the inputs. thisCut is checked here, every call (about a
% microsecond). The other inputs are only named, with the option defaults:
% the rest of the checks are in the gated section below, which can be
% skipped with FigNum=-1 or the MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS variable.
arguments
    storedSkeleton
    thisCut {fcn_VSkel_checkInput(thisCut,'1column_of_numbers',[1 1])}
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

        % Check the storedSkeleton input: the three fields of a stored skeleton
        if ~isstruct(storedSkeleton) || ~all(isfield(storedSkeleton, {'Cuts','Base','Direction'}))
            error('The storedSkeleton input must be a structure with the fields Cuts, Base and Direction, as given by fcn_VSkel_storeSkeleton.');
        end

        % (thisCut is checked by the arguments block above)
    end
end

% A negative cut is always an error (a cheap check, kept in fast mode too:
% without it no stretch is found and the error would be hard to read)
if thisCut < 0
    error('VSkel:shapeAtCutNegative', ['fcn_VSkel_shapeAtCut was given a negative cut (%g). The skeleton only shrinks a shape ' ...
        '(cuts of 0 or more); to grow a shape outward, use fcn_VSkel_polytopeFirstOutwardCut.'], thisCut);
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

% The stretch the cut is in: the last one starting at or before it (a
% small tolerance, so a cut given exactly at an event lands in the stretch
% that starts there). A cut past the last event lands in the last stretch.
thisDepth = find(storedSkeleton.Cuts <= thisCut + 1E-12, 1, 'last');
outlinePoints = storedSkeleton.Base{thisDepth} + storedSkeleton.Direction{thisDepth}*(thisCut - storedSkeleton.Cuts(thisDepth));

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

    % The outline at the start (cut 0) thin gray, the outline at this cut
    % thick blue (the NaN rows break the line between loops)
    startPoints = storedSkeleton.Base{1};
    if ~isempty(startPoints)
        plot(axesHandle, startPoints(:,1), startPoints(:,2), '-', 'Color', 0.6*[1 1 1], 'LineWidth', 1);
    end
    if ~isempty(outlinePoints)
        plot(axesHandle, outlinePoints(:,1), outlinePoints(:,2), '.-', 'Color', [0 0.25 0.6], 'LineWidth', 2, 'MarkerSize', 12);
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
