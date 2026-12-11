%% script_demo_VSkel_shrinkFromEdges
% Demo: shrink a polytope that has a vertical wall inward from its edges,
% with fcn_VSkel_polytopeFindVertexSkeleton and
% fcn_VSkel_polytopeShrinkFromEdges, then check that the wall stays
% vertical.
%
% How to run: first run script_demo_VSkel from the repo root (it puts
% this repo's folders on the path), then either choose this demo from its
% menu, or type:
%       script_demo_VSkel_shrinkFromEdges
%
% This is the body of the old script_demo_VSkel, moved here as it was. It
% does not yet follow the template's demo-script rules (one narrating
% figure; see TO-DO), so it does not yet carry the demo-script template
% line.
%
% This script was written on 2025_04_29 by S. Brennan
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2025_04_29 to 2025_10_02 by Sean Brennan, sbrennan@psu.edu
% - Written as the demo section of script_demo_VSkel (see that script's
%   % revision history)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Moved here, unchanged, from script_demo_VSkel when that script moved
%   % to the IVSG template (template release v1.4). Added this header and
%   % the check that the repo is set up. Removed the placeholder
%   % vertexSkeleton structure (dummy numbers, not used by the demo)
%
% 2026_12_11b by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Calls fcn_VSkel_polytopeFindVertexSkeleton_2DConvex by its corrected
%   % name (the file was renamed from ..._2Dconvex; VertexSkeleton D007)
%
% 2026_12_11c by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - B008, D010, D011: the skeleton now comes from the non-convex
%   % fcn_VSkel_polytopeFindVertexSkeleton, [cut_distance, vertexSkeleton],
%   % and fcn_VSkel_polytopeShrinkFromEdges returns
%   % [shrunk_polytopes, cut_distance, vertexSkeleton]; the checks follow.
%   % The figure is checked by handle (findall), not gcf

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Rewrite to the template's demo-script rules (one narrating figure,
%   % goal, steps and summary, at least 2 s per step), and move the
%   % asserts below into the test script of
%   % fcn_VSkel_polytopeShrinkFromEdges (VertexSkeleton W007)
% - The last assert expects the wall to stay vertical within 5%; the
%   % comment beside it says the error was about 33% when it was written,
%   % but the assert passed on 2026-12-11 (R2025b), so that comment is
%   % out of date: update it in the rewrite


%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VSkel_polytopeShrinkFromEdges','file')
	error('Run script_demo_VSkel first, from the repo root: it puts this repo''s folders on the path.');
end

% The menu sets demoMenuChoice just before it runs this script; this demo
% does not use it yet
if exist('demoMenuChoice','var')
	clear demoMenuChoice
end

%% fcn_VSkel_polytopeShrinkFromEdges - shrinks polytopes from outside edges inward
fig_num = 9001;
figure(fig_num);
clf;

% this polytope has a vertical wall
vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
% assert that the wall is vertical to start (i.e. x position of 1st and 4th
% vertices are equal)
assert(vertices(1,1) == vertices(4,1));
test_polytope.vertices = vertices; %AK: test_polytope is a structure and vertices is a field
% fill in other fields from the vertices field
test_polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(test_polytope);

% perform a small edge shrink
edge_cut = 0.1;
fig_num = 9001;
figure(fig_num);
clf;

% Find the vertex skeleton once (the slow step), and plot it
[cut_distance, vertexSkeleton] = ...
    fcn_VSkel_polytopeFindVertexSkeleton(test_polytope.vertices, fig_num);

% Shrink, reusing the skeleton found above
[shrunk_polytopes, ~, ~] = ...
    fcn_VSkel_polytopeShrinkFromEdges( ...
    test_polytope, edge_cut, ...
    cut_distance, vertexSkeleton);


% Check variable types
assert(isstruct(shrunk_polytopes));
assert(isstruct(vertexSkeleton));
assert(isnumeric(cut_distance));

% Check variable sizes
num_nested = 3; % This is the number of nested figures within the vertex skeleton
assert(length(shrunk_polytopes)==1);
assert(length(vertexSkeleton)==num_nested);
assert(isscalar(cut_distance(1,:)));
assert(length(cut_distance(:,1))==num_nested);

% Make sure plot opened up
assert(~isempty(findall(groot,'Type','figure','Number',fig_num)));


% extract new vertices
new_vertices = shrunk_polytopes.vertices;
% assert that new vertices are within 5% error of having the same x
% position
error_tolerance = 0.05;
vertical_error = abs(new_vertices(1,1)-new_vertices(4,1))/new_vertices(4,1);
% note this error is currently about 33% as of the commit this line was
% added
assert(vertical_error <= error_tolerance,['Wall should be vertical but x positions of start and end point',...
    ' were %d and %d yielding a vertical error of %d. Error tolerance was %d.\n'],...
    new_vertices(1,1),new_vertices(4,1),vertical_error,error_tolerance);
