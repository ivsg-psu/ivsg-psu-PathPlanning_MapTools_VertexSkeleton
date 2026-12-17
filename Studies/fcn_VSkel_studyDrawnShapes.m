function shapes = fcn_VSkel_studyDrawnShapes()
% fcn_VSkel_studyDrawnShapes
% The five outlines Claude drew for the 2026-12-16 research studies
% (pedestrian, horse, tree, cyclist, dog), read from the library's one
% list of test shapes, fcn_VSkel_loadTestShape (where they are named
% 'drawn pedestrian', ...). Each is one counter-clockwise loop, its first
% corner repeated at the end, in metres.
%
% FORMAT:
%
%       shapes = fcn_VSkel_studyDrawnShapes()
%
% OUTPUTS:
%
%      shapes: a 1-by-5 structure array with the fields name (for example
%      'pedestrian') and vertices (an N-by-2 closed loop).
%
% DEPENDENCIES:
%
%      fcn_VSkel_loadTestShape
%
% This function was written on 2026_12_17 by S. Brennan (drafted with
% Claude); it replaces the scratch helper fcn_claudeDrawnShapes the
% studies first used (Q172 A, D069). For the studies in Studies/ only; not
% on the path.
% Questions or comments? sbrennan@psu.edu

shapeNames = {'pedestrian','horse','tree','cyclist','dog'};
shapes = struct('name',{},'vertices',{});
for ith_shape = 1:numel(shapeNames)
    loops = fcn_VSkel_loadTestShape(['drawn ' shapeNames{ith_shape}]);
    shapes(end+1) = struct('name', shapeNames{ith_shape}, 'vertices', loops{1}); %#ok<AGROW>
end
end % Ends fcn_VSkel_studyDrawnShapes
