function [frameCuts, frameDelays] = fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, options)
% fcn_VSkel_animateVertexSkeleton
% Makes an animation of a 2D shape shrinking along its vertex skeleton, and
% saves it as an animated GIF. The shape shrinks at a steady rate. The
% animation pauses briefly where the number of branches (moving vertices)
% changes, and longer where the number of pieces changes, so that each
% event can be seen. Light "ghost" outlines show where the shape used to
% be.
%
% FORMAT:
%
%       [frameCuts, frameDelays] = fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, ...
%           (GifFile=gifFile), (TotalSeconds=totalSeconds), (ShortPause=shortPause), ...
%           (LongPause=longPause), (EndHold=endHold), (Nframes=Nframes), ...
%           (ShowSkeleton=showSkeleton), (FrameSize=frameSize), ...
%           (Weights=weights), (WeightColors=weightColors), ...
%           (FrameCuts=frameCuts), (ShowLeftovers=showLeftovers), ...
%           (VertexLabels=vertexLabels), (EdgeLabels=edgeLabels), ...
%           (CutLabel=cutLabel), (CutLabelFormat=cutLabelFormat), ...
%           (ExpansionZeroCut=expansionZeroCut), (LabelTracking=labelTracking), ...
%           (LabelShrink=labelShrink), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order. Any option not given takes its default.
%
% INPUTS:
%
%      cut_distance: an M x 1 array of the cut distances where the
%      skeleton changes, starting at 0, as given by
%      fcn_VSkel_polytopeFindVertexSkeleton
%
%      vertexSkeleton: the skeleton structure, with one entry per cut
%      distance, as given by fcn_VSkel_polytopeFindVertexSkeleton. Each
%      vertexSkeleton(depth).polytope(k) needs the fields Vertices (one
%      row per vertex), Faces (one row per edge, [start end], inside on
%      the left; zeros(0,2) for a point) and vector_direction_of_unit_cut
%      (one row per vertex).
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      GifFile: the file to save the animation in, for example
%      'shrink.gif'. Default is '' (no file is saved).
%
%      TotalSeconds: the length of the whole animation, pauses included.
%      Default is 10.
%
%      ShortPause: how long, in seconds, the animation stops where the
%      number of branches changes but the number of pieces does not.
%      Default is 0.6.
%
%      LongPause: how long, in seconds, the animation stops where the
%      number of pieces changes. Default is 1.5.
%
%      (For a shape with many events, all pauses together are allowed at
%      most 60 percent of TotalSeconds; past that, every pause is
%      shortened by the same factor.)
%
%      EndHold: how long, in seconds, the last frame is shown. The last
%      event (where the shape finishes) gets this hold, not a pause.
%      Default is 1.
%
%      Nframes: the number of frames of steady shrinking. A frame is added
%      at each event, so the animation has a few more. Default is 60.
%
%      ShowSkeleton: true to draw the paths of the vertices as they form.
%      Default is true.
%
%      FrameSize: the size of each frame, [width height] in pixels.
%      Default is [480 360].
%
%      Weights: for a weighted skeleton (from
%      fcn_VSkel_polytopeFindWeightedSkeleton), the weights given to it,
%      one per input edge (wall). The walls and the skeleton are then
%      coloured by weight. Each weight is scaled to 0..1 by
%         (weight - smallest weight)/(largest weight - smallest weight)
%      (if all weights are equal, every wall gets 0, the low end: no wall
%      is weighted more than another) and given the colour at that place
%      in the WeightColors range:
%        - each edge of the moving shape is drawn in the colour of the wall
%          it lies on, so it keeps that colour through joins and splits
%          (a line segment, two walls on top of each other, is drawn as a
%          thick line in the colour of one wall with a thin line in the
%          colour of the other on top of it);
%        - each path of a vertex is drawn in the colour of the average
%          scaled weight of the walls meeting at that vertex (normally
%          two);
%        - the original shape is drawn thin in its walls' colours (in
%          place of the grey outline), so every frame, the last one
%          included, shows which wall is which;
%        - the fill is light grey, so the colours show, and a colour bar,
%          "Wall weight, low to high", gives the smallest and largest
%          weights.
%      A wall merged from two of different weights has the colour of its
%      merged weight from then on (the skeleton's field wallWeight).
%      The skeleton must have the field wallIndex in every piece, as
%      fcn_VSkel_polytopeFindWeightedSkeleton gives (an error says so if
%      not; without wallWeight, the colours are those of
%      Weights(wallIndex)). Default is [] (no weights: the usual blue shape with orange
%      paths).
%
%      WeightColors: the colour range used with Weights, from the
%      smallest weight to the largest:
%         'blues'    (default) light blue to dark blue:
%                    [0.62 0.79 0.88] to [0.26 0.57 0.78] to [0.03 0.19 0.42]
%         'greenred' green to amber to red:
%                    [0.10 0.62 0.25] to [0.93 0.68 0.05] to [0.80 0.08 0.08]
%      (each a straight blend between the three colours, the middle one at
%      0.5). The two ranges are there because some colour-blind readers
%      cannot tell green from red; 'blues' changes from light to dark, which
%      everyone can see.
%
%      FrameCuts: the cuts to show, one frame each, in the order given: a
%      range with a step (FrameCuts=0:0.01:2), or any list, evenly spaced
%      or not. Any number is allowed. Below 0, the shape grows outward, by
%      any amount: walls vanish, gaps close and holes fill as it grows
%      (fcn_VSkel_outwardSkeleton). For a weighted skeleton (walls at
%      different speeds) this is exact only up to the shape's first outward
%      event (fcn_VSkel_polytopeFirstOutwardCut); a warning says so once if
%      a frame goes past it. Past the last event
%      the shape is gone (see ShowLeftovers). A frame exactly at an event
%      pauses there as usual. Default is [] (Nframes steady steps from 0 to
%      the last event, plus each event).
%
%      ShowLeftovers: for frames past the last event, true to keep drawing
%      the points and line segments the shape ended as; false to draw
%      nothing there. Default is false.
%
%      VertexLabels, EdgeLabels, CutLabel, CutLabelFormat,
%      ExpansionZeroCut, LabelTracking, LabelShrink: labels on each frame, drawn by
%      fcn_VSkel_plotLabels (see its help for each option): corner labels
%      V_1, V_2, ... and edge labels E_1, E_2, ... (false, true or a style
%      structure; default false), and the cut and expansion (CutLabel
%      'none', 'cut', 'expansion' or 'both'; default 'none'). With
%      LabelTracking 'original' (the default) the labels stay on the
%      original corners and walls; with 'inherit' they ride on the
%      shrinking shape, and LabelShrink makes them smaller as the shape
%      shrinks. When CutLabel is shown, it replaces the title "Cut
%      distance ...", centred below the drawing, and keeps one width in
%      every frame.
%
%      FigNum: a figure number to draw the frames in; the last frame stays
%      in it. If empty (the default), the frames are drawn in a hidden
%      figure that is closed afterwards. If set to -1, skips the option
%      checks and debugging, and draws nothing unless GifFile is given. The
%      check of cut_distance always runs (in the arguments block).
%
% OUTPUTS:
%
%      frameCuts: a K x 1 array of the cut distance shown in each frame,
%      from 0 to the last cut distance, including each event exactly
%
%      frameDelays: a K x 1 array of how long, in seconds, each frame is
%      shown. They add up to TotalSeconds (unless there are so many frames
%      that each moving frame would get less than 0.03 s).
%
% DEPENDENCIES:
%
%      fcn_VSkel_checkInput
%      fcn_VSkel_polytopeLoopsFromFaces
%      fcn_VSkel_plotLabels
%      fcn_VSkel_outwardSkeleton
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_VSkel_animateVertexSkeleton for a full test suite.
%
% This function was written on 2026_12_13 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - wrote the code. The timing (10 s, pauses of 0.6 s and 1.5 s, 1 s at
%   % the end) was approved from three example GIFs (VertexSkeleton W011,
%   % D014)
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - reads the skeleton's new form, Vertices, Faces and
%   % vector_direction_of_unit_cut, in place of the closed-loop vertices
%   % field; outlines are drawn by chaining the faces into loops with
%   % fcn_VSkel_polytopeLoopsFromFaces (VertexSkeleton W010, Q025 A, D016)
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - a piece with holes is filled with its holes left open (through
%   % polyshape), its outlines drawn on top (VertexSkeleton W010 part 2)
% - for a shape with many events, the pauses together take at most 60
%   % percent of TotalSeconds, all shortened by one factor, so the
%   % animation stays near its length (Sean, Q038 A)
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new options Weights and WeightColors: for a weighted skeleton, each
%   % edge is drawn in its wall's colour and each vertex path in the
%   % average colour of the walls meeting there, light to dark blue or
%   % green to red, with a colour bar (Sean's request, VertexSkeleton
%   % W018)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new options FrameCuts (any list of cuts, negative ones grow the shape
%   % outward, with a warning past its first outward event) and
%   % ShowLeftovers, and the label options of fcn_VSkel_plotLabels
%   % (VertexLabels, EdgeLabels, CutLabel, CutLabelFormat,
%   % ExpansionZeroCut, LabelTracking) (VertexSkeleton W020, D040-D043)
% - LabelShrink, and the cut label keeps one width over all frames
%   % (Sean's review T010, D044)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - IVSG function template v1.1 line; every plotting call already took the
%   % figure or axes handle, so nothing else changed (VertexSkeleton W030,
%   % Q090 A)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TO-DO lists the lines no test runs (coverage, VertexSkeleton W014); no code changed
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - cut_distance is checked in the arguments block by fcn_VSkel_checkInput
%   % (always), not by DebugTools; the library needs no other repo
%   % (VertexSkeleton W041, D053)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - negative FrameCuts are drawn right however far the shape grows, with
%   % fcn_VSkel_outwardSkeleton; only a weighted skeleton still warns past
%   % its first outward event (VertexSkeleton W070)
% - Weights: a merged wall is coloured by its merged weight, from the
%   % skeleton's new field wallWeight (VertexSkeleton W071)

% TO-DO:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu
% - 2D only; 3D shapes are not drawn
% - Not run by any test (coverage 2026-12-15, W014): lines 277-279, 650 (debug printing), 849 (a second WeightColors check, reached only in fast mode, which skips the first); left as they are


% Declare the inputs. cut_distance is checked here, every call (about a
% microsecond). The other inputs are only named, with the option defaults:
% the rest of the checks are in the gated section below, which can be
% skipped with FigNum=-1 or the MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS variable.
arguments
    cut_distance {fcn_VSkel_checkInput(cut_distance,'1column_of_numbers')}
    vertexSkeleton
    options.GifFile = ''          % File to save the GIF in; '' for none
    options.TotalSeconds = 10     % Length of the whole animation, s
    options.ShortPause = 0.6      % Pause where the number of branches changes, s
    options.LongPause = 1.5       % Pause where the number of pieces changes, s
    options.EndHold = 1           % How long the last frame is shown, s
    options.Nframes = 60          % Frames of steady shrinking
    options.ShowSkeleton = true   % Draw the vertex paths as they form
    options.FrameSize = [480 360] % Frame size, [width height] in pixels
    options.Weights = []          % One weight per input wall, to colour by; [] for none
    options.WeightColors = 'blues' % Colour range for Weights: 'blues' or 'greenred'
    options.FrameCuts = []        % Cuts to show, one frame each; [] for the default steps
    options.ShowLeftovers = false % Past the last event: keep drawing the end points and segments
    options.VertexLabels = false  % Corner labels: false, true or a style structure
    options.EdgeLabels = false    % Edge labels: false, true or a style structure
    options.CutLabel = 'none'     % 'none', 'cut', 'expansion' or 'both'
    options.CutLabelFormat = 'plain' % 'plain' (c, e) or 'worded' (cut, expansion)
    options.ExpansionZeroCut = [] % Cut where e = 0; [] for the last event
    options.LabelTracking = 'original' % 'original' or 'inherit'
    options.LabelShrink = false   % 'inherit' only: false, true (smallest 7 pt) or the smallest font size
    options.FigNum = []           % Figure to draw in; [] hidden, -1 for fast mode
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

        % Check the vertexSkeleton input: one entry per cut distance
        if ~isstruct(vertexSkeleton) || ~isfield(vertexSkeleton,'polytope') || length(vertexSkeleton)~=length(cut_distance)
            error('vertexSkeleton must be a structure with a polytope field and one entry per cut distance.');
        end
        if ~all(isfield(vertexSkeleton(1).polytope,{'Vertices','Faces','vector_direction_of_unit_cut'}))
            error('Each vertexSkeleton(depth).polytope(k) must have the fields Vertices, Faces and vector_direction_of_unit_cut, as given by fcn_VSkel_polytopeFindVertexSkeleton.');
        end

        % Check the GifFile option
        if ~(ischar(options.GifFile) || isstring(options.GifFile))
            error('The GifFile option must be a file name, or '''' for no file.');
        end

        % Check the times and the frame count: positive numbers
        timeOptions = [options.TotalSeconds options.ShortPause options.LongPause options.EndHold];
        if ~isnumeric(timeOptions) || numel(timeOptions)~=4 || any(timeOptions<0)
            error('TotalSeconds, ShortPause, LongPause and EndHold must each be one number, 0 or more.');
        end
        if ~isnumeric(options.Nframes) || ~isscalar(options.Nframes) || options.Nframes<1 || options.Nframes~=round(options.Nframes)
            error('The Nframes option must be a whole number, 1 or more.');
        end
        if ~isnumeric(options.FrameSize) || numel(options.FrameSize)~=2 || any(options.FrameSize<50)
            error('The FrameSize option must be [width height] in pixels, each 50 or more.');
        end

        % Check the Weights option: real numbers, at least one per wall
        % the skeleton names
        if ~isempty(options.Weights)
            if ~isnumeric(options.Weights) || ~isvector(options.Weights) || ~isreal(options.Weights) || any(~isfinite(options.Weights))
                error('The Weights option must be a vector of numbers, one per input edge (wall).');
            end
            if all(arrayfun(@(oneDepth) isfield(oneDepth.polytope,'wallIndex'), vertexSkeleton))
                allWallIndices = vertcat(vertexSkeleton(1).polytope.wallIndex);
                if ~isempty(allWallIndices) && max(allWallIndices)>numel(options.Weights)
                    error('The Weights option has %.0f weights, but the skeleton names wall %.0f: give one weight per input edge.', numel(options.Weights), max(allWallIndices));
                end
            end
        end

        % Check the WeightColors option
        if ~any(strcmpi(string(options.WeightColors),["blues","greenred"]))
            error('The WeightColors option must be ''blues'' or ''greenred''.');
        end

        % Check the FrameCuts and ShowLeftovers options (the label options
        % are checked by fcn_VSkel_plotLabels, on the first frame)
        if ~isempty(options.FrameCuts) && (~isnumeric(options.FrameCuts) || ~isvector(options.FrameCuts) || ~isreal(options.FrameCuts) || any(~isfinite(options.FrameCuts)))
            error('VSkel:animate:badFrameCuts', 'The FrameCuts option must be a vector of cuts (any real numbers), or [] for the default steps.');
        end
        if ~isscalar(options.ShowLeftovers)
            error('The ShowLeftovers option must be true or false.');
        end
    end
end

% Colour by weight? Then every piece needs wallIndex: the wall each face
% lies on (fcn_VSkel_polytopeFindWeightedSkeleton gives it)
weightInfo = [];
if ~isempty(options.Weights)
    if ~all(arrayfun(@(oneDepth) isfield(oneDepth.polytope,'wallIndex'), vertexSkeleton))
        error('VSkel:animateNoWallIndex','To colour by Weights, every vertexSkeleton(depth).polytope(k) needs the field wallIndex (the wall each face lies on), as given by fcn_VSkel_polytopeFindWeightedSkeleton.');
    end
    weightInfo = fcn_INTERNAL_weightInfo(options.Weights, options.WeightColors);
end

% Does user want a GIF file?
flag_save_gif = strlength(string(options.GifFile))>0;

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

Ndepths = length(cut_distance);
maxCut  = cut_distance(end);

% Count the branches and the pieces at each depth. A piece with no edges
% is a point that has finished shrinking: it is not counted, and has no
% branches. A line segment (2 vertices) has 2 branches, one at each end.
[Nbranches, Npieces] = fcn_INTERNAL_countBranchesAndPieces(vertexSkeleton);

% The pause at each event, that is, at each cut distance after the first
eventCuts = cut_distance(2:end);
pauses = zeros(Ndepths-1,1);
for ith_depth = 2:Ndepths
    if Npieces(ith_depth)~=Npieces(ith_depth-1)
        pauses(ith_depth-1) = options.LongPause;
    elseif Nbranches(ith_depth)~=Nbranches(ith_depth-1)
        pauses(ith_depth-1) = options.ShortPause;
    end
end

% The last event is where the shape finishes: it gets the end hold only
if ~isempty(pauses)
    pauses(end) = 0;
end

% A shape with many events would spend most of its time paused. Allow the
% pauses at most 60 percent of the total time: if they would take more,
% shorten all of them by the same factor, so short pauses stay shorter than
% long ones (Sean, Q038 A, 2026-12-13)
maxPauseSeconds = 0.6*options.TotalSeconds;
if sum(pauses) > maxPauseSeconds
    pauses = pauses*(maxPauseSeconds/sum(pauses));
end

% The frames: the cuts given, in their order; or steady steps from 0 to
% the last cut, plus each event exactly
if isempty(options.FrameCuts)
    frameCuts = unique([linspace(0,maxCut,options.Nframes+1)'; eventCuts]);
else
    frameCuts = options.FrameCuts(:);
end
Nframes = length(frameCuts);

% Frames grown outward (cuts below 0) are drawn from the outward skeleton,
% found once here (W070). A weighted skeleton has only its first stretch:
% past it, the outline drawn is not exact
outwardCuts = [];
outwardSkeleton = [];
if min(frameCuts) < 0
    [outwardCuts, outwardSkeleton, exactToCut] = fcn_VSkel_outwardSkeleton(vertexSkeleton, -min(frameCuts), FigNum=-1);
    if min(frameCuts) < exactToCut
        warning('VSkel:animate:pastFirstOutwardEvent', ...
            'FrameCuts go down to %.4g, past the first outward event (%.4g) of a shape whose walls do not all move at a speed of 1, or that has a piece with no area: beyond it, the outline grown outward crosses itself.', ...
            min(frameCuts), exactToCut);
    end
end
flag_has_labels = ~isequal(options.VertexLabels,false) || ~isequal(options.EdgeLabels,false) || ~strcmp(string(options.CutLabel),"none");

% Every value the cut label will show, so that it keeps one width in every
% frame (Sean, T010)
expansionZeroCut = options.ExpansionZeroCut;
if isempty(expansionZeroCut)
    expansionZeroCut = maxCut;
end
allLabelValues = [frameCuts; expansionZeroCut - frameCuts; maxCut];
cutLabelRange = [min(allLabelValues) max(allLabelValues)];

% How long each frame is shown. The frames that are neither a pause nor
% the last share what is left of the total time.
isPauseFrame = false(Nframes,1);
frameDelays  = zeros(Nframes,1);
for ith_event = 1:length(eventCuts)
    if pauses(ith_event)>0
        thisFrame = find(abs(frameCuts-eventCuts(ith_event))<1E-9,1);
        isPauseFrame(thisFrame) = true;
        frameDelays(thisFrame)  = pauses(ith_event);
    end
end
isLastFrame = false(Nframes,1);
isLastFrame(end) = true;
NplainFrames = sum(~isPauseFrame & ~isLastFrame);
plainDelay = max(0.03, (options.TotalSeconds - sum(pauses) - options.EndHold)/max(NplainFrames,1));
frameDelays(~isPauseFrame & ~isLastFrame) = plainDelay;
frameDelays(end) = options.EndHold;

%% Draw the frames and save the GIF
% Frames are drawn only if they are needed: for a GIF file, or to show
% them in a figure
if flag_save_gif || flag_do_plots
    if flag_do_plots
        figHandle = figure(figNum);
        clf(figHandle);
    else
        figHandle = figure('Visible','off');
    end
    set(figHandle,'Units','pixels','Color','w');
    figPosition = get(figHandle,'Position');
    set(figHandle,'Position',[figPosition(1:2) options.FrameSize]);
    axesHandle = axes(figHandle);

    % The axis stays the same in every frame: the original shape (grown to
    % the smallest frame cut, if that is below 0), plus a small margin,
    % larger when labels sit outside the shape
    allVertices = vertcat(vertexSkeleton(1).polytope.Vertices);
    if min(frameCuts) < 0
        largestPieces = outwardSkeleton(end).polytope;
        allVertices = [allVertices; vertcat(largestPieces.Vertices) + ...
            (min(frameCuts) - outwardCuts(end))*vertcat(largestPieces.vector_direction_of_unit_cut)];
    end
    marginFraction = 0.05;
    if flag_has_labels
        marginFraction = 0.12;
    end
    margin = marginFraction*max(max(allVertices,[],1)-min(allVertices,[],1));
    axisLimits = [min(allVertices(:,1))-margin max(allVertices(:,1))+margin min(allVertices(:,2))-margin max(allVertices(:,2))+margin];

    % Ghost outlines: the shape at each event, and at every 1/8 of the way
    ghostCuts = unique([eventCuts; (1:8)'*maxCut/8]);
    ghostColor = [0.85 0.85 0.85];

    % With weights: the shape's fill is light grey so the wall colours
    % show, and a colour bar explains the colours. (The lines are given
    % their colours directly; the axes' colour map is set only so that the
    % colour bar shows the same range.)
    if isempty(weightInfo)
        shapeEdgeColor = [0 0.25 0.6];
        shapeFaceColor = [0.7 0.82 0.95];
    else
        shapeEdgeColor = [0.3 0.3 0.3];      % used only for finished points
        shapeFaceColor = [0.94 0.94 0.94];
        colormap(axesHandle, fcn_INTERNAL_colorsAt(weightInfo.colorStops, linspace(0,1,256)'));
        if weightInfo.maxWeight > weightInfo.minWeight
            set(axesHandle,'CLim',[weightInfo.minWeight weightInfo.maxWeight]);
            colorTicks = [weightInfo.minWeight weightInfo.maxWeight];
        else
            % All weights equal: they all take the low end of the range
            set(axesHandle,'CLim',weightInfo.minWeight + [0 1]);
            colorTicks = weightInfo.minWeight;
        end
        colorbarHandle = colorbar(axesHandle,'eastoutside');
        set(colorbarHandle,'Ticks',colorTicks,'TickLabels',compose('%g',colorTicks));
        colorbarHandle.Label.String = 'Wall weight, low to high';
    end

    frames = cell(Nframes,1);
    for ith_frame = 1:Nframes
        thisCut = frameCuts(ith_frame);
        cla(axesHandle);
        hold(axesHandle,'on');

        % The original shape and the earlier ghosts, very light
        % (with weights, the original shape is drawn thin in its walls'
        % colours instead, so every frame shows which wall is which)
        for ith_polytope = 1:length(vertexSkeleton(1).polytope)
            originalPiece = vertexSkeleton(1).polytope(ith_polytope);
            if isempty(weightInfo)
                originalLoops = fcn_VSkel_polytopeLoopsFromFaces(originalPiece.Vertices, originalPiece.Faces, FigNum=-1);
                for ith_loop = 1:numel(originalLoops)
                    plot(axesHandle,originalLoops{ith_loop}(:,1),originalLoops{ith_loop}(:,2),'-','Color',ghostColor,'LineWidth',1);
                end
            else
                faceWeights = fcn_INTERNAL_scaledFaceWeights(weightInfo, originalPiece);
                for ith_face = 1:size(originalPiece.Faces,1)
                    faceEnds = originalPiece.Vertices(originalPiece.Faces(ith_face,:),:);
                    wallColor = fcn_INTERNAL_colorsAt(weightInfo.colorStops, faceWeights(ith_face));
                    plot(axesHandle,faceEnds(:,1),faceEnds(:,2),'-','Color',wallColor,'LineWidth',1);
                end
            end
        end
        for thisGhostCut = ghostCuts(ghostCuts<thisCut-1E-9)'
            fcn_INTERNAL_drawShape(axesHandle, vertexSkeleton, cut_distance, thisGhostCut, ghostColor, 'none', 0.75, []);
        end

        % The vertex paths so far
        if options.ShowSkeleton
            fcn_INTERNAL_drawSkeleton(axesHandle, vertexSkeleton, cut_distance, thisCut, weightInfo);
        end

        % The shape at this cut: past the last event it is gone, unless
        % its leftover points and segments are to stay; below 0 it is grown
        % outward
        if thisCut < 0
            fcn_INTERNAL_drawShape(axesHandle, outwardSkeleton, outwardCuts, thisCut, shapeEdgeColor, shapeFaceColor, 2, weightInfo);
        elseif thisCut <= maxCut + 1E-9
            fcn_INTERNAL_drawShape(axesHandle, vertexSkeleton, cut_distance, thisCut, shapeEdgeColor, shapeFaceColor, 2, weightInfo);
        elseif options.ShowLeftovers
            fcn_INTERNAL_drawShape(axesHandle, vertexSkeleton, cut_distance, maxCut, shapeEdgeColor, shapeFaceColor, 2, weightInfo);
        end

        axis(axesHandle,'equal');
        axis(axesHandle,axisLimits);
        axis(axesHandle,'off');

        % The labels, if any (fcn_VSkel_plotLabels; its options are
        % checked on the first frame, and its warning past the first
        % outward event is left to the one above)
        if flag_has_labels
            labelFigNum = -1;
            if 1==ith_frame && 0==flag_max_speed
                labelFigNum = [];
            end
            warningState = warning('off','VSkel:plotLabels:pastFirstOutwardEvent');
            fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, thisCut, VertexLabels=options.VertexLabels, ...
                EdgeLabels=options.EdgeLabels, CutLabel=options.CutLabel, CutLabelFormat=options.CutLabelFormat, ...
                ExpansionZeroCut=options.ExpansionZeroCut, CutLabelRange=cutLabelRange, ...
                LabelTracking=options.LabelTracking, LabelShrink=options.LabelShrink, ...
                OutwardSkeleton=struct('Cuts',{outwardCuts},'Skeleton',{outwardSkeleton}), ...
                Axes=axesHandle, FigNum=labelFigNum);
            warning(warningState);
        end
        if strcmp(string(options.CutLabel),"none")
            title(axesHandle,sprintf('Cut distance %.2f',thisCut),'FontWeight','normal');
        end
        drawnow;
        if flag_save_gif
            frames{ith_frame} = print(figHandle,'-RGBImage','-r0');
        end
    end

    if flag_save_gif
        % One colour map for all frames, so that colours do not flicker.
        % With weights there are many more colours (the colour bar's
        % range), so the GIF gets 128 colours instead of 32. Labels add
        % the many shades of smoothed text (more again when they shrink),
        % so with labels it gets 256, the most a GIF can hold (with fewer,
        % the background came out tinted, W020).
        if flag_has_labels
            Ncolors = 256;
        elseif isempty(weightInfo)
            Ncolors = 32;
        else
            Ncolors = 128;
        end
        % The background's own colour (the first frame's corner) is kept
        % exactly in the colour map, so it is never lumped in with a
        % light shade of a line or label and tinted (W020)
        [~,colorMap] = rgb2ind(cat(1,frames{:}),Ncolors-1,'nodither');
        backgroundColor = double(reshape(frames{1}(1,1,:),1,3))/255;
        colorMap = [colorMap; backgroundColor];
        for ith_frame = 1:Nframes
            frameImage = rgb2ind(frames{ith_frame},colorMap,'nodither');
            if 1==ith_frame
                imwrite(frameImage,colorMap,options.GifFile,'gif','LoopCount',Inf,'DelayTime',frameDelays(ith_frame));
            else
                imwrite(frameImage,colorMap,options.GifFile,'gif','WriteMode','append','DelayTime',frameDelays(ith_frame));
            end
        end
    end

    % A hidden figure was only for making the frames
    if ~flag_do_plots
        close(figHandle);
    end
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
    % Nothing more to do: the last frame is left in the figure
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

%% fcn_INTERNAL_countBranchesAndPieces
function [Nbranches, Npieces] = fcn_INTERNAL_countBranchesAndPieces(vertexSkeleton)
% Counts, at each depth, the pieces still shrinking and their moving
% vertices (branches). A finished point (no edges) counts as neither.
Ndepths = length(vertexSkeleton);
Nbranches = zeros(Ndepths,1);
Npieces   = zeros(Ndepths,1);
for ith_depth = 1:Ndepths
    for ith_polytope = 1:length(vertexSkeleton(ith_depth).polytope)
        thisPiece = vertexSkeleton(ith_depth).polytope(ith_polytope);
        if ~isempty(thisPiece.Faces)
            Npieces(ith_depth)   = Npieces(ith_depth) + 1;
            Nbranches(ith_depth) = Nbranches(ith_depth) + size(thisPiece.Vertices,1);
        end
    end
end
end % Ends fcn_INTERNAL_countBranchesAndPieces

%% fcn_INTERNAL_drawShape
function fcn_INTERNAL_drawShape(axesHandle, vertexSkeleton, cut_distance, thisCut, edgeColor, faceColor, lineWidth, weightInfo)
% Draws every piece of the shape at the cut distance thisCut. Loops with
% area are filled with faceColor (unless it is 'none'); line segments and
% points are drawn as lines and dots. With weightInfo (not empty), each
% edge is drawn in the colour of its wall's weight instead
% (fcn_INTERNAL_drawWeightedPiece). For a cut below 0, vertexSkeleton and
% cut_distance are the outward ones (fcn_VSkel_outwardSkeleton), whose cuts
% run down from 0.
if thisCut<0
    thisDepth = find(cut_distance>=thisCut-1E-9,1,'last');
else
    thisDepth = find(cut_distance<=thisCut+1E-9,1,'last');
end
for ith_polytope = 1:length(vertexSkeleton(thisDepth).polytope)
    thisPolytope = vertexSkeleton(thisDepth).polytope(ith_polytope);
    movedVertices = thisPolytope.Vertices + thisPolytope.vector_direction_of_unit_cut*(thisCut-cut_distance(thisDepth));

    % Chain the edges into closed loops, to draw each outline in order
    movedLoops = fcn_VSkel_polytopeLoopsFromFaces(movedVertices, thisPolytope.Faces, FigNum=-1);

    if ~isempty(weightInfo)
        fcn_INTERNAL_drawWeightedPiece(axesHandle, thisPolytope, movedVertices, movedLoops, edgeColor, faceColor, lineWidth, weightInfo);
        continue
    end

    % A piece with holes (more than one loop with area) is filled with its
    % holes left open, then its outlines are drawn on top
    flagHasArea = cellfun(@(thisLoop) length(thisLoop(:,1))>3, movedLoops);
    if sum(flagHasArea)>1 && ~strcmp(faceColor,'none')
        fcn_INTERNAL_fillWithHoles(axesHandle, movedLoops(flagHasArea), faceColor);
        for ith_loop = 1:numel(movedLoops)
            thisLoop = movedLoops{ith_loop};
            plot(axesHandle,thisLoop(:,1),thisLoop(:,2),'.-','Color',edgeColor,'LineWidth',lineWidth,'MarkerSize',4*lineWidth);
        end
        continue
    end

    for ith_loop = 1:numel(movedLoops)
        thisLoop = movedLoops{ith_loop};
        if length(thisLoop(:,1))>3 && ~strcmp(faceColor,'none')
            patch(axesHandle,thisLoop(:,1),thisLoop(:,2),faceColor,'EdgeColor',edgeColor,'LineWidth',lineWidth);
        else
            plot(axesHandle,thisLoop(:,1),thisLoop(:,2),'.-','Color',edgeColor,'LineWidth',lineWidth,'MarkerSize',4*lineWidth);
        end
    end
end
end % Ends fcn_INTERNAL_drawShape

%% fcn_INTERNAL_fillWithHoles
function fcn_INTERNAL_fillWithHoles(axesHandle, loopsWithArea, faceColor)
% Fills a piece with holes: its counter-clockwise loops (outer) minus its
% clockwise loops (holes), using polyshape, with no edge lines. polyshape
% warns when it tidies a loop (for example, two vertices at one place where
% a hole has joined the outline); that is expected here, so its warning is
% switched off, and back as it was at the end.
warningState = warning('off','MATLAB:polyshape:repairedBySimplify');
restoreWarnings = onCleanup(@() warning(warningState));
outerShape = polyshape();
holeShape  = polyshape();
for ith_loop = 1:numel(loopsWithArea)
    openLoop = loopsWithArea{ith_loop}(1:end-1,:);
    signedArea = 0.5*sum(openLoop(:,1).*openLoop([2:end 1],2) - openLoop([2:end 1],1).*openLoop(:,2));
    if signedArea>0
        outerShape = union(outerShape, polyshape(openLoop));
    else
        holeShape = union(holeShape, polyshape(openLoop));
    end
end
plot(axesHandle, subtract(outerShape, holeShape), 'FaceColor', faceColor, 'FaceAlpha', 1, 'EdgeColor', 'none');
end % Ends fcn_INTERNAL_fillWithHoles

%% fcn_INTERNAL_drawSkeleton
function fcn_INTERNAL_drawSkeleton(axesHandle, vertexSkeleton, cut_distance, thisCut, weightInfo)
% Draws the path of each vertex from the start up to the cut distance
% thisCut. Without weights, every path is orange. With weightInfo (not
% empty), each path within a depth gets the colour of the average scaled
% weight of the walls meeting at its vertex in that depth's piece (the
% walls of the faces that start or end there: normally two).
for ith_depth = 1:length(cut_distance)-1
    if cut_distance(ith_depth)>=thisCut
        break
    end
    stepThisDepth = min(thisCut,cut_distance(ith_depth+1)) - cut_distance(ith_depth);
    for ith_polytope = 1:length(vertexSkeleton(ith_depth).polytope)
        thisPolytope = vertexSkeleton(ith_depth).polytope(ith_polytope);
        pathEnds = thisPolytope.Vertices + thisPolytope.vector_direction_of_unit_cut*stepThisDepth;
        if ~isempty(weightInfo)
            faceWeights = fcn_INTERNAL_scaledFaceWeights(weightInfo, thisPolytope);
        end
        for ith_vertex = 1:length(thisPolytope.Vertices(:,1))
            if isempty(weightInfo)
                pathColor = [0.9 0.4 0.1];
                pathWidth = 1;
            else
                % The walls of the faces meeting at this vertex
                flagFaceAtVertex = any(thisPolytope.Faces==ith_vertex,2);
                if ~any(flagFaceAtVertex)
                    pathColor = [0.3 0.3 0.3];   % a finished point: no walls
                else
                    pathColor = fcn_INTERNAL_colorsAt(weightInfo.colorStops, mean(faceWeights(flagFaceAtVertex)));
                end
                pathWidth = 1.5;
            end
            plot(axesHandle,[thisPolytope.Vertices(ith_vertex,1) pathEnds(ith_vertex,1)], ...
                [thisPolytope.Vertices(ith_vertex,2) pathEnds(ith_vertex,2)],'-','Color',pathColor,'LineWidth',pathWidth);
        end
    end
end
end % Ends fcn_INTERNAL_drawSkeleton

%% fcn_INTERNAL_drawWeightedPiece
function fcn_INTERNAL_drawWeightedPiece(axesHandle, thisPolytope, movedVertices, movedLoops, pointColor, faceColor, lineWidth, weightInfo)
% Draws one piece of a weighted skeleton: its area filled with faceColor
% (holes left open), then each edge (face) as its own line, in the colour
% of the wall it lies on. A line segment (two faces on top of each other)
% is drawn as a thick line in the colour of its first face with a thin line
% in the colour of its second on top, so both walls show. A finished point
% is a dot in pointColor.
Nfaces = size(thisPolytope.Faces,1);
if 0==Nfaces
    plot(axesHandle,movedVertices(:,1),movedVertices(:,2),'.','Color',pointColor,'MarkerSize',4*lineWidth);
    return
end

% The fill, with no edge lines
flagHasArea = cellfun(@(thisLoop) length(thisLoop(:,1))>3, movedLoops);
if sum(flagHasArea)>1
    fcn_INTERNAL_fillWithHoles(axesHandle, movedLoops(flagHasArea), faceColor);
elseif 1==sum(flagHasArea)
    loopWithArea = movedLoops{flagHasArea};
    patch(axesHandle,loopWithArea(:,1),loopWithArea(:,2),faceColor,'EdgeColor','none');
end

% The edges, each in its wall's colour
flagIsSegment = 2==size(thisPolytope.Vertices,1);
faceWeights = fcn_INTERNAL_scaledFaceWeights(weightInfo, thisPolytope);
for ith_face = 1:Nfaces
    faceEnds = movedVertices(thisPolytope.Faces(ith_face,:),:);
    faceColorByWeight = fcn_INTERNAL_colorsAt(weightInfo.colorStops, faceWeights(ith_face));
    thisWidth = 1.25*lineWidth;
    if flagIsSegment && 1==ith_face
        thisWidth = 2.5*lineWidth;
    end
    plot(axesHandle,faceEnds(:,1),faceEnds(:,2),'-','Color',faceColorByWeight,'LineWidth',thisWidth);
end
end % Ends fcn_INTERNAL_drawWeightedPiece

%% fcn_INTERNAL_weightInfo
function weightInfo = fcn_INTERNAL_weightInfo(weights, weightColors)
% The weights scaled to 0..1 (smallest weight 0, largest 1; all 0 if they
% are all equal), and the three colours of the chosen range (EDIT HERE to
% change the colours; the header lists them too)
weights = weights(:);
weightInfo.minWeight = min(weights);
weightInfo.maxWeight = max(weights);
weightInfo.scaledWeights = fcn_INTERNAL_scaleWeights(weightInfo, weights);
switch lower(char(weightColors))
    case 'blues'
        % Light blue, middle blue, dark blue
        weightInfo.colorStops = [0.62 0.79 0.88; 0.26 0.57 0.78; 0.03 0.19 0.42];
    case 'greenred'
        % Green, amber, red
        weightInfo.colorStops = [0.10 0.62 0.25; 0.93 0.68 0.05; 0.80 0.08 0.08];
    otherwise
        error('The WeightColors option must be ''blues'' or ''greenred''.');
end
end % Ends fcn_INTERNAL_weightInfo

%% fcn_INTERNAL_scaleWeights
function scaledWeights = fcn_INTERNAL_scaleWeights(weightInfo, weights)
% Weights scaled to 0..1 between the smallest and the largest weight given (all
% 0 if those are equal)
if weightInfo.maxWeight > weightInfo.minWeight
    scaledWeights = (weights - weightInfo.minWeight)/(weightInfo.maxWeight - weightInfo.minWeight);
else
    scaledWeights = zeros(size(weights));
end
end % Ends fcn_INTERNAL_scaleWeights

%% fcn_INTERNAL_scaledFaceWeights
function faceWeights = fcn_INTERNAL_scaledFaceWeights(weightInfo, thisPolytope)
% The scaled weight of each face of a piece: from its wallWeight, which for a
% wall merged from two is the merged weight (W071); in a skeleton without that
% field, from the weight given to the wall its wallIndex names
if isfield(thisPolytope,'wallWeight')
    faceWeights = fcn_INTERNAL_scaleWeights(weightInfo, thisPolytope.wallWeight(:));
else
    faceWeights = weightInfo.scaledWeights(thisPolytope.wallIndex);
end
end % Ends fcn_INTERNAL_scaledFaceWeights

%% fcn_INTERNAL_colorsAt
function colors = fcn_INTERNAL_colorsAt(colorStops, scaledValues)
% The colours at the scaled values (0..1, one per row): a straight blend
% between the three colour stops, which sit at 0, 0.5 and 1
scaledValues = min(max(scaledValues(:),0),1);
colors = interp1([0; 0.5; 1], colorStops, scaledValues);
end % Ends fcn_INTERNAL_colorsAt
