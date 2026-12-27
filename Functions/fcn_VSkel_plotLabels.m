function textHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, thisCut, options)
% fcn_VSkel_plotLabels
% Labels a shape drawn from its vertex skeleton at one cut: its corners
% (V_1, V_2, ...), its edges (E_1, E_2, ...), and the cut and expansion
% (c = 0.40 m, e = 1.20 m). It draws only the labels, into axes that
% already show the shape, so the skeleton plotters
% (fcn_VSkel_plotVertexSkeleton, fcn_VSkel_animateVertexSkeleton) and
% later tools, such as plots of a whole field of shapes, can share it.
%
% The expansion e is the cut read backwards: e = ExpansionZeroCut - cut,
% where ExpansionZeroCut is, by default, the cut at which this shape has
% shrunk away (its last event). So e = 0 where the shape vanishes, and
% e grows as the shape grows back to the original. The cut may be any
% number: past the last event e is below 0 (the shape has not appeared
% yet, as in a field where shapes vanish at different cuts), and below 0
% the shape has grown past its original outline.
%
% FORMAT:
%
%       textHandles = fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, thisCut, ...
%           (VertexLabels=vertexLabels), (EdgeLabels=edgeLabels), ...
%           (CutLabel=cutLabel), (CutLabelFormat=cutLabelFormat), ...
%           (ExpansionZeroCut=expansionZeroCut), (CutLabelRange=cutLabelRange), ...
%           (LabelTracking=labelTracking), (LabelShrink=labelShrink), ...
%           (OutwardSkeleton=outwardSkeleton), (Axes=axesHandle), (FigNum=figNum))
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
%      vertexSkeleton(depth).polytope(k) needs the fields Vertices, Faces
%      and vector_direction_of_unit_cut.
%
%      thisCut: the cut at which the shape is drawn, any number. From 0 to
%      the last event, the shape's corners are found from the skeleton.
%      Below 0, the shape grows outward, by any amount: its corners are
%      found from fcn_VSkel_outwardSkeleton. For a weighted skeleton (walls
%      at different speeds) they are exact only up to the shape's first
%      outward event (fcn_VSkel_polytopeFirstOutwardCut); a warning says so
%      once per call past it. Past the last event,
%      the shape is gone and only the cut label is drawn.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      VertexLabels: false (the default) for no corner labels; true for
%      corner labels in the default style; or a structure that sets the
%      style, with any of the fields
%         Form   - 'subscripted' (the default: V_1, V_2, ... with the
%                  number set low) or 'plain' (1, 2, ...)
%         Offset - how far each label sits from its corner, as a fraction
%                  of the original shape's size (default 0.06)
%      and any property of a MATLAB text object (FontSize, Color,
%      BackgroundColor, EdgeColor, FontWeight, Margin, ...), passed
%      straight to text. A field that is neither is an error that names
%      it. Corner labels always sit outside the shape, away from the
%      corner's skeleton path (inside, a label would lie on its own path).
%      The default style: Color the skeleton's orange [0.9 0.4 0.1],
%      FontSize 9, no box. On a dark background, set BackgroundColor and
%      EdgeColor, for example
%         struct('BackgroundColor', [1 1 1], 'EdgeColor', [0.9 0.4 0.1])
%
%      EdgeLabels: as VertexLabels, for the edges (E_1, E_2, ...), with
%      one more field, Side: 'outside' (the default) or 'inside' the shape.
%      Each label sits beside the middle of its edge. Default style: Color
%      black (the walls' colour), FontSize 9, no box, Offset 0.05.
%
%      CutLabel: 'none' (the default), 'cut', 'expansion' or 'both': which
%      values to show, centred below the drawing (below the axes and their
%      tick labels), so it never covers a corner or edge label. It is
%      written in a fixed-width font, with the same number of decimals and
%      a place kept for a minus sign, so its width never changes from cut
%      to cut and its words do not move (Sean, T010).
%
%      CutLabelFormat: 'plain' (the default: c =  0.40 m, e =  1.20 m) or
%      'worded' (cut =  0.40 m, expansion =  1.20 m).
%
%      CutLabelRange: [smallest largest] values the cut label must fit,
%      so that a series of plots (an animation) keeps one width: the
%      number of digits before the point comes from the largest size in
%      it. Default is [] (this plot's values, the shape's last event and
%      ExpansionZeroCut). The number of decimals comes from the shape's
%      last event (3 significant figures of it).
%
%      ExpansionZeroCut: the cut at which the expansion is 0. Default is
%      [] (this shape's last event, cut_distance(end)). A plot of many
%      shapes can pass one value for all of them, so each shape's e counts
%      from the same moment.
%
%      LabelTracking: how corners and edges are numbered as the shape
%      shrinks:
%         'original' (the default) - the labels mark the original corners
%                  and walls (at a cut of 0) and stay there, whatever the
%                  cut, while the shape shrinks inside them.
%         'inherit' - the labels ride on the shape at this cut. Corners
%                  start numbered 1 to N; where corners merge, the corner
%                  left takes the smallest of their numbers; where a
%                  corner splits in two (a split of the shape), both keep
%                  its number. Each edge keeps the number of the wall it
%                  lies on (the smallest, if two walls come to lie on one
%                  line and cover the same stretch of it; walls on one
%                  line but in different places keep their own numbers).
%                  (Sean's rule, D043; the stretch, Q124 B, B032.) The
%                  same rule holds as the shape grows outward (a cut below
%                  0), where corners also merge and walls vanish.
%      Corners and walls are numbered in the order of the skeleton's first
%      depth (the input shape after its clean-up), piece by piece.
%
%      LabelShrink: with LabelTracking 'inherit', false (the default) to
%      keep the labels' size; true to make each piece's corner and edge
%      labels smaller as the piece gets smaller (their font size, and
%      their distance from the shape, scaled by the piece's size against
%      the original shape's), never below 7 points (Sean, T010b: smaller
%      is hard to read in a GIF frame); or a number, the
%      smallest font size to use. Labels on the original shape
%      ('original') never shrink.
%
%      OutwardSkeleton: only to save time when one shape is labelled at many
%      cuts below 0: a structure with the fields Cuts and Skeleton, the
%      first two outputs of fcn_VSkel_outwardSkeleton for this shape, grown
%      at least as far as thisCut needs. No warning is given with it. Default
%      is [] (found here when it is needed).
%
%      Axes: the axes to draw in. Default is [] (the axes of FigNum, or
%      the current axes).
%
%      FigNum: a figure number to draw in, when Axes is not given. This
%      function only draws, so it always draws: if FigNum is empty (the
%      default), it draws into the current axes (making a figure if none
%      is open). If set to -1, skips the option checks and debugging, and
%      draws into Axes or the current axes. The check of cut_distance
%      always runs (in the arguments block).
%
% OUTPUTS:
%
%      textHandles: a structure with the handles of the text drawn, in
%      the fields Vertex, Edge and Cut (empty where none). Their Tags are
%      'VSkel_vertexLabel', 'VSkel_edgeLabel' and 'VSkel_cutLabel', and
%      each corner or edge label's UserData is its number.
%
% DEPENDENCIES:
%
%      fcn_VSkel_checkInput
%      fcn_VSkel_outwardSkeleton
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_VSkel_plotLabels for a full test suite.
%
% This function was written on 2026_12_15 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - wrote the code: corner, edge and cut labels for the skeleton plotters
%   % (VertexSkeleton W020; D040-D043, chosen from four mock-up sheets)
% - the cut label centred below the drawing, with no border, in a
%   % fixed-width font with fixed decimals (option CutLabelRange); new
%   % option LabelShrink (Sean's review T010, D044)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - IVSG function template v1.1 line; every label was already drawn with
%   % the axes handle, so nothing else changed (VertexSkeleton W030,
%   % Q090 A)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TO-DO lists the lines no test runs (coverage, VertexSkeleton W014); no code changed
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - 'inherit': an edge takes the number of a wall on its line only if
%   % that wall also covers part of it (B032, Q124 B); TO-DO lines moved
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - cut_distance is checked in the arguments block by fcn_VSkel_checkInput
%   % (always), not by DebugTools; the library needs no other repo
%   % (VertexSkeleton W041, D053)
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - 'inherit' labels follow a shape grown outward by any amount, with
%   % fcn_VSkel_outwardSkeleton (new option OutwardSkeleton); only a weighted
%   % skeleton still warns past its first outward event (VertexSkeleton W070)

% TO-DO:
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu
% - 2D only
% - labels of neighbouring corners can overlap on finely detailed shapes;
%   % nothing moves them apart
% - Not run by any test (coverage 2026-12-15, W014): lines 228-230, 429 (debug printing), 586-588 (fallback for a corner no earlier corner reaches; not expected), 637 (cannot be reached: corner numbers are never NaN); left as they are


% Declare the inputs. cut_distance is checked here, every call (about a
% microsecond). The other inputs are only named, with the option defaults:
% the rest of the checks are in the gated section below, which can be
% skipped with FigNum=-1 or the MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS variable.
arguments
    cut_distance {fcn_VSkel_checkInput(cut_distance,'1column_of_numbers')}
    vertexSkeleton
    thisCut
    options.VertexLabels = false          % Corner labels: false, true or a style structure
    options.EdgeLabels = false            % Edge labels: false, true or a style structure
    options.CutLabel = 'none'             % 'none', 'cut', 'expansion' or 'both'
    options.CutLabelFormat = 'plain'      % 'plain' (c, e) or 'worded' (cut, expansion)
    options.ExpansionZeroCut = []         % Cut where e = 0; [] for the last event
    options.CutLabelRange = []            % [smallest largest] values the cut label must fit; [] for this plot's
    options.LabelTracking = 'original'    % 'original' or 'inherit'
    options.LabelShrink = false           % 'inherit' only: false, true (smallest 7 pt) or the smallest font size
    options.OutwardSkeleton = []          % Cuts and Skeleton from fcn_VSkel_outwardSkeleton; [] to find them here
    options.Axes = []                     % Axes to draw in; [] for FigNum's or the current axes
    options.FigNum = []                   % Figure to draw in; [] current, -1 for fast mode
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
        if ~isstruct(vertexSkeleton) || ~isfield(vertexSkeleton,'polytope') || length(vertexSkeleton)~=length(cut_distance) ...
                || ~all(isfield(vertexSkeleton(1).polytope,{'Vertices','Faces','vector_direction_of_unit_cut'}))
            error('VSkel:plotLabels:badSkeleton', ['vertexSkeleton must be a structure with one entry per cut distance, each with a polytope ' ...
                'field holding Vertices, Faces and vector_direction_of_unit_cut, as given by fcn_VSkel_polytopeFindVertexSkeleton.']);
        end

        % Check the thisCut input: one real number
        if ~isnumeric(thisCut) || ~isscalar(thisCut) || ~isreal(thisCut) || ~isfinite(thisCut)
            error('VSkel:plotLabels:badCut', 'thisCut must be one real number (any value).');
        end

        % Check the label options: false, true, or a style structure
        fcn_INTERNAL_checkStyle(options.VertexLabels, 'VertexLabels', {'Form','Offset'});
        fcn_INTERNAL_checkStyle(options.EdgeLabels, 'EdgeLabels', {'Form','Offset','Side'});

        % Check the word options
        if ~any(strcmp(string(options.CutLabel), ["none","cut","expansion","both"]))
            error('VSkel:plotLabels:badOption', 'The CutLabel option must be ''none'', ''cut'', ''expansion'' or ''both''.');
        end
        if ~any(strcmp(string(options.CutLabelFormat), ["plain","worded"]))
            error('VSkel:plotLabels:badOption', 'The CutLabelFormat option must be ''plain'' or ''worded''.');
        end
        if ~any(strcmp(string(options.LabelTracking), ["original","inherit"]))
            error('VSkel:plotLabels:badOption', 'The LabelTracking option must be ''original'' or ''inherit''.');
        end

        % Check the CutLabelRange and LabelShrink options
        if ~isempty(options.CutLabelRange) && (~isnumeric(options.CutLabelRange) || numel(options.CutLabelRange)~=2 || any(~isfinite(options.CutLabelRange)))
            error('VSkel:plotLabels:badOption', 'The CutLabelRange option must be [smallest largest], or [] for this plot''s values.');
        end
        if ~isscalar(options.LabelShrink) || ~(islogical(options.LabelShrink) || (isnumeric(options.LabelShrink) && options.LabelShrink>=0))
            error('VSkel:plotLabels:badOption', 'The LabelShrink option must be false, true, or the smallest font size (a number).');
        end

        % Check the OutwardSkeleton option
        if ~isempty(options.OutwardSkeleton) && (~isstruct(options.OutwardSkeleton) || ~isscalar(options.OutwardSkeleton) || ~all(isfield(options.OutwardSkeleton,{'Cuts','Skeleton'})))
            error('VSkel:plotLabels:badOption', 'The OutwardSkeleton option must be a structure with the fields Cuts and Skeleton (from fcn_VSkel_outwardSkeleton), or [].');
        end

        % Check the ExpansionZeroCut and Axes options
        if ~isempty(options.ExpansionZeroCut) && (~isnumeric(options.ExpansionZeroCut) || ~isscalar(options.ExpansionZeroCut) || ~isfinite(options.ExpansionZeroCut))
            error('VSkel:plotLabels:badOption', 'The ExpansionZeroCut option must be one number, or [] for the last event.');
        end
        if ~isempty(options.Axes) && ~(isscalar(options.Axes) && isgraphics(options.Axes,'axes'))
            error('VSkel:plotLabels:badOption', 'The Axes option must be an axes handle, or [] for the current axes.');
        end
    end
end

% Where to draw: the axes given, else the figure given, else the current
% axes
if ~isempty(options.Axes)
    axesHandle = options.Axes;
elseif ~isempty(options.FigNum) && ~isequal(options.FigNum,-1)
    figHandle = figure(options.FigNum);
    axesHandle = get(figHandle,'CurrentAxes');
    if isempty(axesHandle)
        axesHandle = axes('Parent',figHandle);
    end
else
    axesHandle = gca;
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

textHandles = struct('Vertex', gobjects(0,1), 'Edge', gobjects(0,1), 'Cut', gobjects(0,1));

% The styles: the defaults (D042), with the user's fields on top
vertexStyle = fcn_INTERNAL_style(options.VertexLabels, struct('Form','subscripted','Offset',0.06,'Side','outside'), ...
    {'Color',[0.9 0.4 0.1],'FontSize',9});
edgeStyle = fcn_INTERNAL_style(options.EdgeLabels, struct('Form','subscripted','Offset',0.05,'Side','outside'), ...
    {'Color',[0 0 0],'FontSize',9});

% The original shape's size, for the label offsets and the tolerances
originalVertices = vertcat(vertexSkeleton(1).polytope.Vertices);
shapeSize = max(max(originalVertices,[],1) - min(originalVertices,[],1));
if isempty(shapeSize) || shapeSize==0
    shapeSize = 1;
end
lastCut = cut_distance(end);
tolerance = 1E-9*max(1,shapeSize);

% The pieces to label, with their corners where they are drawn, each
% corner's number and each edge's number
if vertexStyle.Show || edgeStyle.Show
    labelSkeleton = vertexSkeleton;
    if strcmp(string(options.LabelTracking), "original")
        labelDepth = 1;
        moveBy = 0;
        [vertexNumbers, edgeNumbers] = fcn_INTERNAL_originalNumbers(vertexSkeleton);
    else
        labelCuts = cut_distance;
        if thisCut < 0
            % Grown outward: the outward skeleton, whose cuts run down from 0
            if ~isempty(options.OutwardSkeleton)
                labelCuts = options.OutwardSkeleton.Cuts;
                labelSkeleton = options.OutwardSkeleton.Skeleton;
            else
                [labelCuts, labelSkeleton, exactToCut] = fcn_VSkel_outwardSkeleton(vertexSkeleton, -thisCut, FigNum=-1);
                if thisCut < exactToCut
                    warning('VSkel:plotLabels:pastFirstOutwardEvent', ...
                        ['The cut %.4g is past the first outward event (%.4g) of a shape whose walls do not all move at a speed of 1, or that has a piece with no area: ' ...
                        'the corners grown outward no longer give the exact outline (it crosses itself).'], thisCut, exactToCut);
                end
            end
        end
        [allVertexNumbers, allEdgeNumbers] = fcn_INTERNAL_inheritNumbers(labelCuts, labelSkeleton, 1E-6*shapeSize);
        if thisCut > lastCut + tolerance
            labelDepth = [];      % the shape is gone: no corner or edge labels
        elseif thisCut < 0
            labelDepth = find(labelCuts >= thisCut - tolerance, 1, 'last');
            moveBy = thisCut - labelCuts(labelDepth);
        else
            labelDepth = find(labelCuts <= thisCut + tolerance, 1, 'last');
            moveBy = thisCut - labelCuts(labelDepth);
        end
        if ~isempty(labelDepth)
            vertexNumbers = allVertexNumbers{labelDepth};
            edgeNumbers = allEdgeNumbers{labelDepth};
        end
    end

    % Shrinking labels (LabelShrink, 'inherit' only): the smallest font
    % size, or 0 for no shrinking
    smallestFont = 0;
    if strcmp(string(options.LabelTracking), "inherit") && ~isequal(options.LabelShrink, false) && ~isequal(options.LabelShrink, 0)
        smallestFont = 7;
        if ~islogical(options.LabelShrink)
            smallestFont = options.LabelShrink;
        end
    end

    if ~isempty(labelDepth)
        for ith_piece = 1:numel(labelSkeleton(labelDepth).polytope)
            thisPiece = labelSkeleton(labelDepth).polytope(ith_piece);
            pieceCorners = thisPiece.Vertices + thisPiece.vector_direction_of_unit_cut*moveBy;
            % This piece's size against the original shape's, for LabelShrink
            sizeRatio = 1;
            if smallestFont > 0
                sizeRatio = min(1, max(max(pieceCorners,[],1) - min(pieceCorners,[],1))/shapeSize);
            end
            if vertexStyle.Show
                textHandles.Vertex = [textHandles.Vertex; fcn_INTERNAL_cornerLabels(axesHandle, pieceCorners, ...
                    thisPiece.vector_direction_of_unit_cut, vertexNumbers{ith_piece}, ...
                    fcn_INTERNAL_shrinkStyle(vertexStyle, sizeRatio, smallestFont), shapeSize)];
            end
            if edgeStyle.Show
                textHandles.Edge = [textHandles.Edge; fcn_INTERNAL_edgeLabels(axesHandle, pieceCorners, ...
                    thisPiece.Faces, edgeNumbers{ith_piece}, fcn_INTERNAL_shrinkStyle(edgeStyle, sizeRatio, smallestFont), shapeSize)];
            end
        end
    end
end

% The cut and expansion label
if ~strcmp(string(options.CutLabel), "none")
    expansionZeroCut = options.ExpansionZeroCut;
    if isempty(expansionZeroCut)
        expansionZeroCut = lastCut;
    end
    labelRange = options.CutLabelRange;
    if isempty(labelRange)
        labelRange = [thisCut, expansionZeroCut - thisCut, lastCut, expansionZeroCut, 0];
    end
    textHandles.Cut = fcn_INTERNAL_cutLabel(axesHandle, thisCut, expansionZeroCut - thisCut, ...
        char(options.CutLabel), char(options.CutLabelFormat), fcn_INTERNAL_numberFormat(labelRange, lastCut));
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
% Nothing more to plot: the labels are the plot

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

%% fcn_INTERNAL_checkStyle
function fcn_INTERNAL_checkStyle(labelOption, optionName, ownFields)
% A label option is false, true, or a structure whose fields are this
% function's own (ownFields) or properties of a MATLAB text object
if (islogical(labelOption) || isnumeric(labelOption)) && isscalar(labelOption)
    return
end
if ~isstruct(labelOption) || ~isscalar(labelOption)
    error('VSkel:plotLabels:badStyle', 'The %s option must be false, true, or a style structure.', optionName);
end
sampleText = matlab.graphics.primitive.Text;
deleteSample = onCleanup(@() delete(sampleText));
fieldNames = fieldnames(labelOption);
for ith_field = 1:numel(fieldNames)
    thisField = fieldNames{ith_field};
    if strcmp(thisField,'Side') && ~any(strcmp(ownFields,'Side'))
        error('VSkel:plotLabels:badStyle', 'The field Side is for EdgeLabels only: corner labels always sit outside the shape (inside, a label would lie on its own skeleton path).');
    end
    if ~any(strcmp(ownFields, thisField)) && ~isprop(sampleText, thisField)
        error('VSkel:plotLabels:badStyle', 'The %s structure has the field %s, which is neither %s nor a property of a text object.', ...
            optionName, thisField, strjoin(ownFields, ', '));
    end
end
if isfield(labelOption,'Form') && ~any(strcmp(string(labelOption.Form), ["subscripted","plain"]))
    error('VSkel:plotLabels:badStyle', 'The %s field Form must be ''subscripted'' or ''plain''.', optionName);
end
if isfield(labelOption,'Side') && ~any(strcmp(string(labelOption.Side), ["outside","inside"]))
    error('VSkel:plotLabels:badStyle', 'The %s field Side must be ''outside'' or ''inside''.', optionName);
end
if isfield(labelOption,'Offset') && (~isnumeric(labelOption.Offset) || ~isscalar(labelOption.Offset) || labelOption.Offset<0)
    error('VSkel:plotLabels:badStyle', 'The %s field Offset must be one number, 0 or more (a fraction of the shape''s size).', optionName);
end
end % Ends fcn_INTERNAL_checkStyle

%% fcn_INTERNAL_style
function labelStyle = fcn_INTERNAL_style(labelOption, ownDefaults, textDefaults)
% The style to draw with: Show (true or false), Form, Offset, Side, and
% TextArguments, the name-value pairs for text (the defaults first, the
% user's after, so the user's win)
labelStyle = ownDefaults;
labelStyle.Show = false;
labelStyle.TextArguments = textDefaults;
if isstruct(labelOption)
    labelStyle.Show = true;
    fieldNames = fieldnames(labelOption);
    for ith_field = 1:numel(fieldNames)
        thisField = fieldNames{ith_field};
        if any(strcmp(thisField, {'Form','Offset','Side'}))
            labelStyle.(thisField) = labelOption.(thisField);
        else
            labelStyle.TextArguments = [labelStyle.TextArguments {thisField, labelOption.(thisField)}];
        end
    end
else
    labelStyle.Show = logical(labelOption);
end
labelStyle.Form = char(labelStyle.Form);
labelStyle.Side = char(labelStyle.Side);
end % Ends fcn_INTERNAL_style

%% fcn_INTERNAL_originalNumbers
function [vertexNumbers, edgeNumbers] = fcn_INTERNAL_originalNumbers(vertexSkeleton)
% The original corners and walls, numbered piece by piece in the order of
% the skeleton's first depth: one cell per piece
Npieces = numel(vertexSkeleton(1).polytope);
vertexNumbers = cell(1,Npieces);
edgeNumbers = cell(1,Npieces);
lastVertex = 0;
lastEdge = 0;
for ith_piece = 1:Npieces
    Ncorners = size(vertexSkeleton(1).polytope(ith_piece).Vertices,1);
    Nedges = size(vertexSkeleton(1).polytope(ith_piece).Faces,1);
    vertexNumbers{ith_piece} = lastVertex + (1:Ncorners)';
    edgeNumbers{ith_piece} = lastEdge + (1:Nedges)';
    lastVertex = lastVertex + Ncorners;
    lastEdge = lastEdge + Nedges;
end
end % Ends fcn_INTERNAL_originalNumbers

%% fcn_INTERNAL_inheritNumbers
function [allVertexNumbers, allEdgeNumbers] = fcn_INTERNAL_inheritNumbers(cut_distance, vertexSkeleton, matchDistance)
% The numbers of every depth's corners and edges by Sean's rule (D043).
% cut_distance may also run down from 0 (an outward skeleton, W070): the
% steps are then below 0 and the corners move outward.
% At each event, every corner of the next depth sits where one or more
% corners of this depth arrive: it takes the smallest of their numbers
% (merged corners), or the number of the one that arrives there (a corner
% that splits in two gives both halves its number). Every edge of the
% next depth lies on the line of one or more edges of this depth, moved
% to the event, in the same direction: it takes the smallest of the
% numbers of those that also cover part of it there (B032), which are the
% walls' numbers.
Ndepths = numel(cut_distance);
allVertexNumbers = cell(1,Ndepths);
allEdgeNumbers = cell(1,Ndepths);
[allVertexNumbers{1}, allEdgeNumbers{1}] = fcn_INTERNAL_originalNumbers(vertexSkeleton);
for ith_depth = 1:Ndepths-1
    stepToEvent = cut_distance(ith_depth+1) - cut_distance(ith_depth);

    % This depth's corners at the event, and its edges' lines there
    arrivedCorners = zeros(0,2);
    arrivedNumbers = zeros(0,1);
    linePoints = zeros(0,2);
    lineDirections = zeros(0,2);
    lineNumbers = zeros(0,1);
    lineReaches = zeros(0,1);
    for ith_piece = 1:numel(vertexSkeleton(ith_depth).polytope)
        thisPiece = vertexSkeleton(ith_depth).polytope(ith_piece);
        movedCorners = thisPiece.Vertices + thisPiece.vector_direction_of_unit_cut*stepToEvent;
        arrivedCorners = [arrivedCorners; movedCorners]; %#ok<AGROW>
        arrivedNumbers = [arrivedNumbers; allVertexNumbers{ith_depth}{ith_piece}(:)]; %#ok<AGROW>
        for ith_face = 1:size(thisPiece.Faces,1)
            % The direction from the edge at the start of the depth, where
            % it still has length; the line through its moved start
            startCorner = thisPiece.Faces(ith_face,1);
            endCorner = thisPiece.Faces(ith_face,2);
            edgeVector = thisPiece.Vertices(endCorner,:) - thisPiece.Vertices(startCorner,:);
            if norm(edgeVector)==0
                continue
            end
            linePoints = [linePoints; movedCorners(startCorner,:)]; %#ok<AGROW>
            lineDirections = [lineDirections; edgeVector/norm(edgeVector)]; %#ok<AGROW>
            lineNumbers = [lineNumbers; allEdgeNumbers{ith_depth}{ith_piece}(ith_face)]; %#ok<AGROW>
            % How far along its line the moved edge reaches (B032): from
            % its moved start (0) to its moved end
            lineReaches = [lineReaches; (movedCorners(endCorner,:) - movedCorners(startCorner,:))*(edgeVector'/norm(edgeVector))]; %#ok<AGROW>
        end
    end

    % The next depth's corners and edges take their numbers
    nextPieces = vertexSkeleton(ith_depth+1).polytope;
    allVertexNumbers{ith_depth+1} = cell(1,numel(nextPieces));
    allEdgeNumbers{ith_depth+1} = cell(1,numel(nextPieces));
    for ith_piece = 1:numel(nextPieces)
        thisPiece = nextPieces(ith_piece);
        Ncorners = size(thisPiece.Vertices,1);
        cornerNumbers = nan(Ncorners,1);
        for ith_corner = 1:Ncorners
            distances = sqrt(sum((arrivedCorners - thisPiece.Vertices(ith_corner,:)).^2, 2));
            flagArrivedHere = distances <= matchDistance;
            if ~any(flagArrivedHere)
                % Not expected: take the nearest corner's number
                [~, nearestCorner] = min(distances);
                flagArrivedHere = false(size(distances));
                flagArrivedHere(nearestCorner) = true;
            end
            cornerNumbers(ith_corner) = min(arrivedNumbers(flagArrivedHere));
        end
        allVertexNumbers{ith_depth+1}{ith_piece} = cornerNumbers;

        Nedges = size(thisPiece.Faces,1);
        edgeNumbers = nan(Nedges,1);
        for ith_face = 1:Nedges
            edgeStart = thisPiece.Vertices(thisPiece.Faces(ith_face,1),:);
            edgeVector = thisPiece.Vertices(thisPiece.Faces(ith_face,2),:) - edgeStart;
            if norm(edgeVector)==0 || isempty(lineNumbers)
                continue
            end
            edgeDirection = edgeVector/norm(edgeVector);
            edgeMiddle = edgeStart + edgeVector/2;
            % Same direction, and the middle on the line
            flagSameDirection = lineDirections*edgeDirection' > 1 - 1E-6;
            offLine = abs((edgeMiddle(1)-linePoints(:,1)).*lineDirections(:,2) - (edgeMiddle(2)-linePoints(:,2)).*lineDirections(:,1));
            flagOnLine = flagSameDirection & offLine <= matchDistance;
            % B032: of the walls on the line, those whose moved edge covers
            % part of this edge (two rooms' tops can share a line far
            % apart); walls that only touch it end to end do not count. If
            % none covers it, all walls on the line, as before
            edgeFrom = (edgeStart - linePoints)*edgeDirection';
            edgeTo = edgeFrom + norm(edgeVector);
            flagOverlaps = flagOnLine & ...
                edgeFrom < max(0,lineReaches) - matchDistance & ...
                edgeTo > min(0,lineReaches) + matchDistance;
            if any(flagOverlaps)
                edgeNumbers(ith_face) = min(lineNumbers(flagOverlaps));
            elseif any(flagOnLine)
                edgeNumbers(ith_face) = min(lineNumbers(flagOnLine));
            end
        end
        allEdgeNumbers{ith_depth+1}{ith_piece} = edgeNumbers;
    end
end
end % Ends fcn_INTERNAL_inheritNumbers

%% fcn_INTERNAL_cornerLabels
function labelHandles = fcn_INTERNAL_cornerLabels(axesHandle, corners, unitCutVectors, cornerNumbers, labelStyle, shapeSize)
% One label per corner, outside the shape: away from the corner along the
% opposite of its unit-cut vector (the direction it moves as the shape
% shrinks). A finished point (no direction) gets its label up and right.
Ncorners = size(corners,1);
labelHandles = gobjects(0,1);
for ith_corner = 1:Ncorners
    if isnan(cornerNumbers(ith_corner))
        continue
    end
    inward = unitCutVectors(ith_corner,:);
    if norm(inward) < 1E-12
        outward = [1 1]/sqrt(2);
    else
        outward = -inward/norm(inward);
    end
    labelPlace = corners(ith_corner,:) + labelStyle.Offset*shapeSize*outward;
    labelHandles(end+1,1) = text(axesHandle, labelPlace(1), labelPlace(2), fcn_INTERNAL_labelText('V', cornerNumbers(ith_corner), labelStyle.Form), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'Tag', 'VSkel_vertexLabel', ...
        'UserData', cornerNumbers(ith_corner), labelStyle.TextArguments{:}); %#ok<AGROW>
end
end % Ends fcn_INTERNAL_cornerLabels

%% fcn_INTERNAL_edgeLabels
function labelHandles = fcn_INTERNAL_edgeLabels(axesHandle, corners, faces, edgeNumbers, labelStyle, shapeSize)
% One label per edge, beside its middle: outside the shape (the right of
% the edge, since the inside is on its left) or inside
labelHandles = gobjects(0,1);
sideSign = 1;
if strcmp(labelStyle.Side, 'inside')
    sideSign = -1;
end
for ith_face = 1:size(faces,1)
    if isnan(edgeNumbers(ith_face))
        continue
    end
    edgeStart = corners(faces(ith_face,1),:);
    edgeVector = corners(faces(ith_face,2),:) - edgeStart;
    if norm(edgeVector) < 1E-12
        continue % an edge of no length has no side to label
    end
    unitAlong = edgeVector/norm(edgeVector);
    outwardNormal = [unitAlong(2) -unitAlong(1)];
    labelPlace = edgeStart + edgeVector/2 + sideSign*labelStyle.Offset*shapeSize*outwardNormal;
    labelHandles(end+1,1) = text(axesHandle, labelPlace(1), labelPlace(2), fcn_INTERNAL_labelText('E', edgeNumbers(ith_face), labelStyle.Form), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'Tag', 'VSkel_edgeLabel', ...
        'UserData', edgeNumbers(ith_face), labelStyle.TextArguments{:}); %#ok<AGROW>
end
end % Ends fcn_INTERNAL_edgeLabels

%% fcn_INTERNAL_labelText
function labelText = fcn_INTERNAL_labelText(letter, labelNumber, form)
% 'subscripted': V_{3} (TeX sets the number low); 'plain': 3
if strcmp(form, 'plain')
    labelText = sprintf('%.0f', labelNumber);
else
    labelText = sprintf('%s_{%.0f}', letter, labelNumber);
end
end % Ends fcn_INTERNAL_labelText

%% fcn_INTERNAL_shrinkStyle
function labelStyle = fcn_INTERNAL_shrinkStyle(labelStyle, sizeRatio, smallestFont)
% For LabelShrink: the style's font size times sizeRatio, never below
% smallestFont (and never above the style's own size), and its distance
% from the shape scaled the same way. smallestFont 0: unchanged.
if smallestFont <= 0
    return
end
fontSizeAt = find(strcmp(labelStyle.TextArguments(1:2:end), 'FontSize'), 1, 'last');
fullSize = labelStyle.TextArguments{2*fontSizeAt};
shrunkSize = min(fullSize, max(smallestFont, fullSize*sizeRatio));
labelStyle.Offset = labelStyle.Offset*shrunkSize/fullSize;
labelStyle.TextArguments = [labelStyle.TextArguments {'FontSize', shrunkSize}];
end % Ends fcn_INTERNAL_shrinkStyle

%% fcn_INTERNAL_numberFormat
function numberFormat = fcn_INTERNAL_numberFormat(labelRange, lastCut)
% The printf format for the cut label's numbers, the same for every value
% in labelRange: a place for the sign (a space when positive), enough
% digits before the point for the largest size, and 3 significant figures
% of the shape's last event after it
largestSize = max(abs(labelRange));
integerDigits = 1;
if largestSize >= 1
    integerDigits = floor(log10(largestSize)) + 1;
end
decimals = 2;
if lastCut > 0
    decimals = max(0, 2 - floor(log10(lastCut)));
end
fieldWidth = 1 + integerDigits + (decimals>0) + decimals;
numberFormat = sprintf('%% %d.%df', fieldWidth, decimals);
end % Ends fcn_INTERNAL_numberFormat

%% fcn_INTERNAL_cutLabel
function labelHandle = fcn_INTERNAL_cutLabel(axesHandle, cutValue, expansionValue, cutLabel, cutLabelFormat, numberFormat)
% The cut and expansion, centred below the drawing (below the axes and
% their tick labels), with no border, in a fixed-width font: every value
% has the same width, so the label's words never move (Sean, T010)
if strcmp(cutLabelFormat, 'worded')
    cutText = ['cut = ' sprintf(numberFormat, cutValue) ' m'];
    expansionText = ['expansion = ' sprintf(numberFormat, expansionValue) ' m'];
else
    cutText = ['c = ' sprintf(numberFormat, cutValue) ' m'];
    expansionText = ['e = ' sprintf(numberFormat, expansionValue) ' m'];
end
switch cutLabel
    case 'cut'
        labelString = cutText;
    case 'expansion'
        labelString = expansionText;
    otherwise
        labelString = [cutText ',  ' expansionText];
end
% Below the axes: past their tick labels and x label (TightInset), as a
% fraction of the axes' height
axesPosition = get(axesHandle, 'Position');
tightInset = get(axesHandle, 'TightInset');
belowAxes = -tightInset(2)/axesPosition(4) - 0.02;
labelHandle = text(axesHandle, 0.5, belowAxes, labelString, 'Units', 'normalized', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', 9, 'FontName', 'FixedWidth', ...
    'Interpreter', 'none', 'EdgeColor', 'none', 'Clipping', 'off', 'Tag', 'VSkel_cutLabel');
end % Ends fcn_INTERNAL_cutLabel
