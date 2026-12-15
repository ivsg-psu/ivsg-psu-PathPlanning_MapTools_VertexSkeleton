function [shrunk_polytopes, cut_distance, vertexSkeleton] = ...
    fcn_VSkel_polytopeShrinkFromEdges_fast(...
    shrinker,...
    edge_cut,...
    oldInput3,...
    oldInput4,...
    oldInput5,...
    oldInput6,...
    options)
% fcn_VSkel_polytopeShrinkFromEdges_fast cuts edges off a polytope, fast
% Each edge is moved inward by the same distance, edge_cut. This fast
% variant does NOT check inputs, never plots, and fills only the vertices
% field of each output polytope (no areas, radii, etc.). The full version,
% fcn_VSkel_polytopeShrinkFromEdges, calls this function for the shrinking
% and then fills in the other fields.
%
% This is implemented in four steps:
% 1. Calculate the vertex skeleton of the polytope, or use the skeleton if
% the user provides it as inputs. This is by far the slowest step, and it
% only needs to be done once per polytope.
%
% 2. Find the skeleton stage (the depth) that the cut falls in: the last
% depth whose cut_distance is at or below edge_cut. The rest of the cut,
% the "residual cut", is edge_cut minus that depth's cut_distance.
%
% 3. Move the vertices of each piece (polytope) at that depth by its
% vector_direction_of_unit_cut times the residual cut. As a shape
% shrinks, it can split into several pieces (a dumbbell splits into two),
% so the output can hold several polytopes.
%
% 4. Pieces the cut has gone past (they vanished), and pieces that are
% only a point or a line segment, are left out, unless KeepCollapsed
% is 1. With it, they are kept as the point or segment they
% collapsed to, including points that collapsed at earlier depths.
%
% FORMAT:
%
% [shrunk_polytopes, cut_distance, vertexSkeleton] = ...
%     fcn_VSkel_polytopeShrinkFromEdges_fast(...
%     shrinker,...
%     edge_cut,...
%     (CutDistance=cut_distance, VertexSkeleton=vertexSkeleton),...
%     (KeepCollapsed=keepCollapsed),...
%     (FigNum=figNum))
%
% The older positional form still works, for existing callers; it will
% be removed once no caller uses it. Its allowed calls are:
%     (shrinker, edge_cut)
%     (shrinker, edge_cut, fig_num)
%     (shrinker, edge_cut, cut_distance, vertexSkeleton)
%     (shrinker, edge_cut, cut_distance, vertexSkeleton, fig_num)
%     (shrinker, edge_cut, cut_distance, vertexSkeleton, flag_keepCollapsed, fig_num)
% Old name -> new name: cut_distance -> CutDistance, vertexSkeleton ->
% VertexSkeleton, flag_keepCollapsed -> KeepCollapsed, fig_num -> FigNum.
%
% How the two forms are told apart: the old form's meaning depends on how
% many positional inputs are given (the 3rd is fig_num when there are 3,
% cut_distance when there are 4 or more). So the function counts them
% with nargin, which in a function with an arguments block counts only
% the positional inputs, not the Name=Value options. Giving an input both
% ways at once (for example a positional fig_num and FigNum) is an error.
% An empty value counts as not given.
%
% INPUTS:
%
%     shrinker: the polytope to shrink, a structure whose vertices field
%     is filled: an (M+1)-by-2 matrix, counter-clockwise, first row
%     repeated at the end. A polytope with holes also has the field holes:
%     a cell array of closed loops, each running clockwise, inside the
%     outer loop (VertexSkeleton D015). Without a holes field (or with an
%     empty one) the polytope has no holes.
%
%     edge_cut: how far (m) every edge moves inward, measured
%     perpendicular to the edge. Zero or more.
%
%    (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     CutDistance, VertexSkeleton: the outputs of
%     fcn_VSkel_polytopeFindVertexSkeleton(shrinker.vertices, -1), or of
%     an earlier call to this function for the same polytope. Giving them
%     skips step 1, the slow step. Give both, or neither.
%
%     KeepCollapsed: 0 (default) leaves out pieces that vanished or
%     are only a point or segment; 1 keeps them as the point or segment
%     they collapsed to.
%
%     FigNum: accepted so the calls match the full version, and ignored:
%     this fast variant never plots.
%
% OUTPUTS:
%
%     shrunk_polytopes: a 1-by-n structure array, one element per piece
%     left after the cut, with only the vertices field filled. A point is
%     a 2-by-2 matrix (the point twice); a segment is 3-by-2 (closed).
%     When nothing is left, a 0-by-0 structure array with the field
%     vertices. If any piece left has holes, every piece also has the
%     field holes: a 1-by-H cell array of the piece's holes, each a closed
%     clockwise loop (an empty cell array for a piece without holes); the
%     vertices field is then the piece's outer loop. A hole that has joined
%     the outline is no longer a hole: it is part of the outer loop. When
%     no piece has holes, there is no holes field, as before.
%
%     cut_distance, vertexSkeleton: the skeleton used (the outputs of
%     fcn_VSkel_polytopeFindVertexSkeleton), to pass back in on the next
%     call for the same polytope.
%
% DEPENDENCIES:
%
%     fcn_VSkel_polytopeFindVertexSkeleton
%     fcn_VSkel_polytopeLoopsFromFaces
%
% EXAMPLES:
%
% See the script: script_test_fcn_VSkel_polytopeShrinkFromEdges
% for a full test suite.
%
% This function was written on 2021_08_02 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% Revision History:
% 2021_08_02 - S. Brennan
% -- first write of code
% 2022_02_13 - S.Brennan
% -- supress MATLAB's warning about flags
% 2025_04_25 by Sean Brennan
% -- added global debugging options
% -- switched input checking to fcn_DebugTools_checkInputsToFunctions
% 2025_04_29 by Sean Brennan
% -- Moved code into VSkel library
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- B008, D010, D011: moved to the non-convex vertex skeleton,
%    [cut_distance, vertexSkeleton] from fcn_VSkel_polytopeFindVertexSkeleton.
%    Outputs are now [shrunk_polytopes, cut_distance, vertexSkeleton]; the
%    output can hold several polytopes when a shape splits. The old
%    skeleton inputs (new_vertices, new_projection_vectors, cut_distance)
%    are no longer accepted. New optional input flag_keepCollapsed.
% -- This function now holds the shrinking calculation for both versions;
%    fcn_VSkel_polytopeShrinkFromEdges calls it.
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - takes Name=Value options (CutDistance, VertexSkeleton, KeepCollapsed,
%   % FigNum last), as in the IVSG template; the older positional form
%   % still works (VertexSkeleton W006, D020)
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - reads the skeleton's new form, Vertices, Faces and
%   % vector_direction_of_unit_cut (VertexSkeleton W010, Q025 A, D016);
%   % its own output, shrunk_polytopes, keeps the closed-loop vertices
%   % field, made by chaining the faces with
%   % fcn_VSkel_polytopeLoopsFromFaces
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - shapes with holes (VertexSkeleton W010 part 2): a shrinker may give
%   % its holes in a field holes; a piece left with holes keeps its outer
%   % loop in vertices and its holes in a new field holes, a cell array of
%   % closed clockwise loops (the field is there only when some piece has
%   % holes)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - IVSG function template v1.1 line; this function has no plotting code,
%   % so nothing else changed (VertexSkeleton W030, Q090 A)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TO-DO lists the lines no test runs (coverage, VertexSkeleton W014); no code changed

% TO DO
% - Coverage 2026-12-15 (W014): every line is run by a test


% Declare the inputs. This block only names the inputs and sets the
% defaults: it has no class, size, or validator checks, so it adds little
% time to each call.
arguments
    shrinker
    edge_cut
    oldInput3 = [] % old positional form: fig_num (3 inputs) or cut_distance (4 or more)
    oldInput4 = [] % old positional form: vertexSkeleton
    oldInput5 = [] % old positional form: fig_num (5 inputs) or flag_keepCollapsed (6)
    oldInput6 = [] % old positional form: fig_num (6 inputs)
    options.CutDistance = []    % new Name=Value form; skeleton cut distances to reuse
    options.VertexSkeleton = [] % new Name=Value form; skeleton to reuse
    options.KeepCollapsed = []  % new Name=Value form; 1 keeps points and segments (default 0)
    options.FigNum = []         % new Name=Value form; ignored (this variant never plots)
end

%% Read the optional inputs
% This fast variant checks nothing and never plots.

% Read the old positional form. Its meaning depends on how many positional
% inputs were given. With an arguments block, nargin counts only the
% positional inputs (measured 2026-12-13), not the Name=Value options.
Npositional = nargin;
old_cut_distance = [];
old_vertexSkeleton = [];
old_flag_keepCollapsed = [];
old_fig_num = [];
switch Npositional
    case 3 % (shrinker, edge_cut, fig_num)
        old_fig_num = oldInput3;
    case 4 % (shrinker, edge_cut, cut_distance, vertexSkeleton)
        old_cut_distance = oldInput3;
        old_vertexSkeleton = oldInput4;
    case 5 % (shrinker, edge_cut, cut_distance, vertexSkeleton, fig_num)
        old_cut_distance = oldInput3;
        old_vertexSkeleton = oldInput4;
        old_fig_num = oldInput5;
    case 6 % (shrinker, edge_cut, cut_distance, vertexSkeleton, flag_keepCollapsed, fig_num)
        old_cut_distance = oldInput3;
        old_vertexSkeleton = oldInput4;
        old_flag_keepCollapsed = oldInput5;
        old_fig_num = oldInput6;
end

% Merge the two forms of each optional input: giving one both ways is an
% error; otherwise use the one given, then the default. (An empty value
% counts as not given.) The figure number is merged only to catch it
% being given twice; this variant never plots.
cut_distance       = fcn_INTERNAL_mergeInput(old_cut_distance, options, 'CutDistance', []);
vertexSkeleton     = fcn_INTERNAL_mergeInput(old_vertexSkeleton, options, 'VertexSkeleton', []);
flag_keepCollapsed = fcn_INTERNAL_mergeInput(old_flag_keepCollapsed, options, 'KeepCollapsed', 0);
fcn_INTERNAL_mergeInput(old_fig_num, options, 'FigNum', []);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% STEP 1. Calculate the vertex skeleton, unless the user gave it
% A shrinker with holes gives them in its holes field, a cell array of
% closed clockwise loops; the skeleton is then found for the outer loop
% and its holes together (VertexSkeleton W010)
if isempty(cut_distance) || isempty(vertexSkeleton)
    if isfield(shrinker,'holes') && ~isempty(shrinker.holes)
        [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([{shrinker.vertices}, reshape(shrinker.holes,1,[])], -1);
    else
        [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(shrinker.vertices, -1);
    end
end

%% STEP 2. Find the depth the cut falls in, and the residual cut
depth = find(cut_distance <= edge_cut, 1, 'last');
if isempty(depth)
    error('fcn_VSkel_polytopeShrinkFromEdges_fast: edge_cut must be zero or more; it was %g.', edge_cut);
end
residual_cut = edge_cut - cut_distance(depth);

%% STEP 3 and 4. Move each piece at that depth by the residual cut
% A small tolerance, the same one the skeleton code uses, so that rounding
% does not make a piece vanish exactly at its collapse point.
tolerance = 1E-8;

shrunk_polytopes = struct('vertices',{});

% With the flag on, keep the points that collapsed at earlier depths. The
% skeleton lists each such point once, at the depth after it collapsed,
% and does not carry it to later depths. A point is a piece with one
% vertex and no edges; it is returned as the closed loop [a; a].
if flag_keepCollapsed
    for ith_depth = 1:(depth-1)
        for ith_piece = 1:length(vertexSkeleton(ith_depth).polytope)
            this_piece = vertexSkeleton(ith_depth).polytope(ith_piece);
            if size(this_piece.Vertices,1) <= 1
                shrunk_polytopes(end+1).vertices = fcn_INTERNAL_closedLoop(this_piece.Vertices, this_piece.Faces); %#ok<AGROW>
            end
        end
    end
end

pieces = vertexSkeleton(depth).polytope;
for ith_piece = 1:length(pieces)
    this_piece = pieces(ith_piece);

    % Has the cut gone past the point where this piece vanishes?
    flag_vanished = residual_cut > (this_piece.min_cut + tolerance);

    % Is this piece only a point (1 vertex) or a segment (2), no area?
    flag_hasNoArea = size(this_piece.Vertices,1) <= 2;

    if (flag_vanished || flag_hasNoArea) && ~flag_keepCollapsed
        continue; % Left out (Q015 A, Q016 A)
    end

    % A vanished piece stops where it collapsed: at its own min_cut. The
    % output keeps the closed-loop form: the first vertex repeated at the
    % end (a point is 2 rows, a segment 3)
    this_cut = min(residual_cut, this_piece.min_cut);
    movedVertices = this_piece.Vertices + this_piece.vector_direction_of_unit_cut*this_cut;
    pieceLoops = fcn_INTERNAL_closedLoop(movedVertices, this_piece.Faces);
    if iscell(pieceLoops)
        % A piece with holes: the outer loop (its first loop) in vertices,
        % the holes in the field holes
        shrunk_polytopes(end+1).vertices = pieceLoops{1}; %#ok<AGROW>
        shrunk_polytopes(end).holes = reshape(pieceLoops(2:end),1,[]);
    else
        shrunk_polytopes(end+1).vertices = pieceLoops; %#ok<AGROW>
    end
end

% If any piece has holes, every piece has the field holes: an empty cell
% array for the pieces without
if isfield(shrunk_polytopes,'holes')
    for ith_piece = 1:length(shrunk_polytopes)
        if isempty(shrunk_polytopes(ith_piece).holes)
            shrunk_polytopes(ith_piece).holes = cell(1,0);
        end
    end
end

end % Ends function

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

%% fcn_INTERNAL_mergeInput
function mergedValue = fcn_INTERNAL_mergeInput(oldValue, options, optionName, defaultValue)
% Merges one optional input given in the old positional form (oldValue)
% and the new Name=Value form (the field optionName of options). Giving it
% both ways is an error; otherwise the one given is used, then the
% default. An empty value counts as not given.
mergedValue = defaultValue;
if isfield(options,optionName) && ~isempty(options.(optionName))
    if ~isempty(oldValue)
        error('fcn_VSkel_polytopeShrinkFromEdges_fast: %s was given twice: as an old positional input and as %s. Give only %s.', ...
            optionName, optionName, optionName);
    end
    mergedValue = options.(optionName);
elseif ~isempty(oldValue)
    mergedValue = oldValue;
end
end % Ends fcn_INTERNAL_mergeInput

%% fcn_INTERNAL_closedLoop
function closedVertices = fcn_INTERNAL_closedLoop(pieceVertices, pieceFaces)
% Turns one piece of the skeleton (Vertices and Faces) back into the
% closed-loop form of this function's output: the vertices in order, the
% first repeated at the end. A piece with more than one loop (one with
% holes) gives a cell array of its loops, the outer loop first.
pieceLoops = fcn_VSkel_polytopeLoopsFromFaces(pieceVertices, pieceFaces, FigNum=-1);
if isscalar(pieceLoops)
    closedVertices = pieceLoops{1};
else
    closedVertices = pieceLoops;
end
end % Ends fcn_INTERNAL_closedLoop
