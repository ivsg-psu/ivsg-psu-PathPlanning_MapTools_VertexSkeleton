function [shrunk_polytopes, cut_distance, vertexSkeleton] = ...
    fcn_VSkel_polytopeShrinkFromEdges_fast(...
    shrinker,...
    edge_cut,...
    varargin)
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
% only a point or a line segment, are left out, unless flag_keepCollapsed
% is 1. With the flag, they are kept as the point or segment they
% collapsed to, including points that collapsed at earlier depths.
%
% FORMAT:
%
% [shrunk_polytopes, cut_distance, vertexSkeleton] = ...
%     fcn_VSkel_polytopeShrinkFromEdges_fast(...
%     shrinker,...
%     edge_cut,...
%     (cut_distance, vertexSkeleton),...
%     (flag_keepCollapsed),...
%     (fig_num))
%
% The allowed calls are:
%     (shrinker, edge_cut)
%     (shrinker, edge_cut, fig_num)
%     (shrinker, edge_cut, cut_distance, vertexSkeleton)
%     (shrinker, edge_cut, cut_distance, vertexSkeleton, fig_num)
%     (shrinker, edge_cut, cut_distance, vertexSkeleton, flag_keepCollapsed, fig_num)
%
% INPUTS:
%
%     shrinker: the polytope to shrink, a structure whose vertices field
%     is filled: an (M+1)-by-2 matrix, counter-clockwise, first row
%     repeated at the end.
%
%     edge_cut: how far (m) every edge moves inward, measured
%     perpendicular to the edge. Zero or more.
%
%    (OPTIONAL INPUTS)
%
%     cut_distance, vertexSkeleton: the outputs of
%     fcn_VSkel_polytopeFindVertexSkeleton(shrinker.vertices, -1), or of
%     an earlier call to this function for the same polytope. Giving them
%     skips step 1, the slow step. Give both, or [] for both.
%
%     flag_keepCollapsed: 0 (default) leaves out pieces that vanished or
%     are only a point or segment; 1 keeps them as the point or segment
%     they collapsed to.
%
%     fig_num: accepted so the calls match the full version, and ignored:
%     this fast variant never plots.
%
% OUTPUTS:
%
%     shrunk_polytopes: a 1-by-n structure array, one element per piece
%     left after the cut, with only the vertices field filled. A point is
%     a 2-by-2 matrix (the point twice); a segment is 3-by-2 (closed).
%     When nothing is left, a 0-by-0 structure array with the field
%     vertices.
%
%     cut_distance, vertexSkeleton: the skeleton used (the outputs of
%     fcn_VSkel_polytopeFindVertexSkeleton), to pass back in on the next
%     call for the same polytope.
%
% DEPENDENCIES:
%
%     fcn_VSkel_polytopeFindVertexSkeleton
%
% EXAMPLES:
%
% See the script: script_test_fcn_VSkel_polytopeShrinkFromEdges
% for a full test suite.
%
% This function was written on 2021_08_02 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%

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

% TO DO
% -- none

%% Read the optional inputs
% This fast variant checks nothing and never plots.
cut_distance = [];
vertexSkeleton = [];
flag_keepCollapsed = 0;
if nargin>=4
    cut_distance = varargin{1};
    vertexSkeleton = varargin{2};
end
if nargin==6
    flag_keepCollapsed = varargin{3};
end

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
if isempty(cut_distance) || isempty(vertexSkeleton)
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(shrinker.vertices, -1);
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
% and does not carry it to later depths.
if flag_keepCollapsed
    for ith_depth = 1:(depth-1)
        for ith_piece = 1:length(vertexSkeleton(ith_depth).polytope)
            these_vertices = vertexSkeleton(ith_depth).polytope(ith_piece).vertices;
            if size(these_vertices,1) <= 2
                shrunk_polytopes(end+1).vertices = these_vertices; %#ok<AGROW>
            end
        end
    end
end

pieces = vertexSkeleton(depth).polytope;
for ith_piece = 1:length(pieces)
    this_piece = pieces(ith_piece);

    % Has the cut gone past the point where this piece vanishes?
    flag_vanished = residual_cut > (this_piece.min_cut + tolerance);

    % Is this piece only a point (2 rows) or a segment (3 rows), no area?
    flag_hasNoArea = size(this_piece.vertices,1) <= 3;

    if (flag_vanished || flag_hasNoArea) && ~flag_keepCollapsed
        continue; % Left out (Q015 A, Q016 A)
    end

    % A vanished piece stops where it collapsed: at its own min_cut
    this_cut = min(residual_cut, this_piece.min_cut);
    shrunk_polytopes(end+1).vertices = ...
        this_piece.vertices + this_piece.vector_direction_of_unit_cut*this_cut; %#ok<AGROW>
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

% (none)
