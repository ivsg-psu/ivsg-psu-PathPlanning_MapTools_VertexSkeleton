% script_study_VSkel_clearanceW046.m
% A research study of 2026-12-16 (drafted with Claude), moved into the repo
% on 2026-12-17 (Q172 A, D069) so it can be rerun: see Studies/README.md.
% Not on the path. Run from MATLAB with run('<repo>/Studies/script_study_VSkel_clearanceW046.m').
studyRun_main();
function studyRun_main()
% W046 check (drafted with Claude, 2026-12-16): at every skeleton graph
% node, compare the cut (the skeleton's clearance) with the true distance
% from the node to the outline. With a mitered (straight-skeleton)
% offset, the cut can be larger than the true distance only where the
% offset has passed a corner. Large differences explain the bulges seen
% when the full skeleton is expanded back. Writes clearanceW046.txt.
scratch  = fullfile(tempdir,'VSkel_Studies'); % results (.txt, .mat) go here
if ~isfolder(scratch), mkdir(scratch); end
repoRoot = fileparts(fileparts(mfilename('fullpath'))); % this file is in <repo>/Studies
cd(repoRoot);
evalc('evalin(''base'',''run(''''script_demo_VSkel.m'''')'')');
addpath(fileparts(mfilename('fullpath'))); % the study helpers in Studies/
fid = fopen(fullfile(scratch,'clearanceW046.txt'),'w','n','UTF-8');
cleanupObj = onCleanup(@() fclose('all')); %#ok<NASGU>
warningState = warning('off','all');
restoreWarnings = onCleanup(@() warning(warningState)); %#ok<NASGU>
drawn = fcn_VSkel_studyDrawnShapes();
names = {drawn.name, 'rectangle 4x1', 'L, unequal widths'};
verts = {drawn.vertices, [0 0; 4 0; 4 1; 0 1; 0 0]};
L = fcn_VSkel_loadTestShape('L, unequal widths'); verts{end+1} = L{1};
for s = 1:numel(names)
    v = verts{s};
    [~, cuts, skel] = evalc('fcn_VSkel_polytopeFindVertexSkeleton(v, -1)');
    [nodes, edges] = fcn_VSkel_pruneVertexSkeleton(cuts, skel, Levels=0, FigNum=-1);
    % the cut at each node, from the edges that touch it
    nodeCut = nan(size(nodes,1),1);
    for e = 1:size(edges,1)
        nodeCut(edges(e,1)) = edges(e,3); nodeCut(edges(e,2)) = edges(e,4);
    end
    trueDist = fcn_INTERNAL_distToBoundary(nodes, v);
    excess = nodeCut - trueDist;
    [worst, iw] = max(excess);
    fprintf(fid,'%-20s nodes %4d | cut minus true distance: max %.4f m at (%.3f, %.3f) (cut %.4f, true %.4f); nodes over 1 mm: %d; final cut %.4f\n', ...
        names{s}, size(nodes,1), worst, nodes(iw,1), nodes(iw,2), nodeCut(iw), trueDist(iw), sum(excess>1e-3), cuts(end));
    % Which depth and piece holds the worst node, and is it a line-segment piece?
    for d = 1:numel(skel)
        for p = 1:numel(skel(d).polytope)
            P = skel(d).polytope(p);
            if any(vecnorm(P.Vertices - nodes(iw,:),2,2) < 1e-9)
                fprintf(fid,'      worst node is in depth %d (cut %.4f), piece %d with %d vertices\n', d, cuts(d), p, size(P.Vertices,1));
            end
        end
    end
end
end

function d = fcn_INTERNAL_distToBoundary(points, v)
% Distance from each point to the closed outline v (N x 2, closed)
d = inf(size(points,1),1);
for i = 1:size(v,1)-1
    A = v(i,:); B = v(i+1,:); AB = B - A;
    t = max(0, min(1, ((points - A)*AB')/max(AB*AB',eps)));
    closest = A + t*AB;
    d = min(d, vecnorm(points - closest,2,2));
end
end
