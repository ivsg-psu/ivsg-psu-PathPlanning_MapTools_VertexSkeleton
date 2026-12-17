% script_study_VSkel_pruneLadderW046.m
% A research study of 2026-12-16 (drafted with Claude), moved into the repo
% on 2026-12-17 (Q172 A, D069) so it can be rerun: see Studies/README.md.
% Not on the path. Run from MATLAB with run('<repo>/Studies/script_study_VSkel_pruneLadderW046.m').
studyRun_main();
function studyRun_main()
% W046 part 2 (drafted with Claude, 2026-12-16): a finer ladder of
% simpler shapes than pruning by levels, and the obvious competitor.
% (1) Skeleton ladder: the skeleton graph's straight pieces are joined
%     into arcs (chains between nodes where the graph branches or ends).
%     A dead-end arc is pruned when its significance, its length minus the
%     rise of its radius (the "extended distance" idea of medial-axis
%     pruning), is below tau; repeated until no such arc is left. Kept
%     arcs are expanded back (circle of radius min(cut, true distance)).
% (2) Outline ladder (the competitor): the outline itself simplified with
%     reducepoly (Douglas-Peucker), tolerance tau/2.
% Both are compared with the full outline in pixels, as in part 1, and
% by the corners a renderer would need (the skeleton shape simplified
% with the same tolerance, tau/2).
% Writes pruneLadderW046.txt, .mat and figures into the repo's Images/.
scratch  = fullfile(tempdir,'VSkel_Studies'); % results (.txt, .mat) go here
if ~isfolder(scratch), mkdir(scratch); end
repoRoot = fileparts(fileparts(mfilename('fullpath'))); % this file is in <repo>/Studies
imageFolder = fullfile(repoRoot,'Images');
cd(repoRoot);
evalc('evalin(''base'',''run(''''script_demo_VSkel.m'''')'')');
addpath(fileparts(mfilename('fullpath'))); % the study helpers in Studies/
fid = fopen(fullfile(scratch,'pruneLadderW046.txt'),'w','n','UTF-8');
cleanupObj = onCleanup(@() fclose('all')); %#ok<NASGU>
fprintf(fid,'%s\n',char(datetime('now','Format','yyyy-MM-dd HH:mm')));
warningState = warning('off','all');
restoreWarnings = onCleanup(@() warning(warningState)); %#ok<NASGU>

% ---------- EDIT HERE ----------
focalPixels = 800;
distances = logspace(log10(5), log10(300), 30);
supersample = 4;
circleSides = 64;
tauFractions = [0 0.005 0.01 0.02 0.04 0.08 0.16];   % of the shape's size
% ---------- end of EDIT HERE ----------

drawn = fcn_VSkel_studyDrawnShapes();
shapes = struct('name',{drawn.name},'vertices',{drawn.vertices});
bush = fcn_VSkel_loadTestShape('single bush');
shapes(end+1) = struct('name','single bush (traced)','vertices',bush{1});

ladder = struct([]);
for s = 1:numel(shapes)
    v = shapes(s).vertices;
    original = polyshape(v(1:end-1,:));
    sizeShape = max(range(v,1));
    [~, cuts, skel] = evalc('fcn_VSkel_polytopeFindVertexSkeleton(v, -1)');
    [nodes, edges] = fcn_VSkel_pruneVertexSkeleton(cuts, skel, Levels=0, FigNum=-1);
    trueDist = fcn_INTERNAL_distToBoundary(nodes, v);
    radius = nan(size(nodes,1),1);
    for e = 1:size(edges,1)
        radius(edges(e,1)) = min(edges(e,3), trueDist(edges(e,1)));
        radius(edges(e,2)) = min(edges(e,4), trueDist(edges(e,2)));
    end
    [arcs, arcOfEdge] = fcn_INTERNAL_arcs(nodes, edges);
    fprintf(fid,'\n%s: %d corners, %d straight pieces, %d arcs\n', shapes(s).name, size(v,1)-1, size(edges,1), numel(arcs));
    for tau = tauFractions*sizeShape
        keptArcs = fcn_INTERNAL_pruneBySignificance(arcs, nodes, radius, tau);
        keptEdges = ismember(arcOfEdge, find(keptArcs));
        edgesR = edges(keptEdges,:);
        edgesR(:,3) = radius(edgesR(:,1)); edgesR(:,4) = radius(edgesR(:,2));
        rebuilt = fcn_INTERNAL_expand(nodes, edgesR, circleSides);
        tol = max(tau/2, 0.001*sizeShape);
        skelPoly = fcn_INTERNAL_simplify(rebuilt, tol);
        outlinePoly = fcn_INTERNAL_simplify(original, tol);
        r = struct('shape',shapes(s).name,'tauFraction',tau/sizeShape,'keptArcs',sum(keptArcs),'allArcs',numel(arcs));
        r.skelCorners = fcn_INTERNAL_countCorners(skelPoly);
        r.outlineCorners = fcn_INTERNAL_countCorners(outlinePoly);
        r.originalCorners = size(v,1)-1;
        r.skelMissing = area(subtract(original, skelPoly))/area(original);
        r.skelExtra   = area(subtract(skelPoly, original))/area(original);
        r.outlineMissing = area(subtract(original, outlinePoly))/area(original);
        r.outlineExtra   = area(subtract(outlinePoly, original))/area(original);
        r.skelPixels = zeros(1,numel(distances)); r.outlinePixels = zeros(1,numel(distances));
        for d = 1:numel(distances)
            r.skelPixels(d)    = fcn_INTERNAL_pixelDifference(original, skelPoly, distances(d), focalPixels, supersample);
            r.outlinePixels(d) = fcn_INTERNAL_pixelDifference(original, outlinePoly, distances(d), focalPixels, supersample);
        end
        r.skelSwitch = fcn_INTERNAL_firstStaysBelow(distances, r.skelPixels, 1);
        r.outlineSwitch = fcn_INTERNAL_firstStaysBelow(distances, r.outlinePixels, 1);
        r.skelPoly = skelPoly; r.outlinePoly = outlinePoly;
        ladder = [ladder r]; %#ok<AGROW>
        fprintf(fid,'  tau %5.3f: arcs %3d/%3d | skeleton shape: corners %3d, missing %5.2f%%, extra %5.2f%%, 1 px from %6.1f m | outline simplified: corners %3d, missing %5.2f%%, extra %5.2f%%, 1 px from %6.1f m\n', ...
            r.tauFraction, r.keptArcs, r.allArcs, r.skelCorners, 100*r.skelMissing, 100*r.skelExtra, r.skelSwitch, ...
            r.outlineCorners, 100*r.outlineMissing, 100*r.outlineExtra, r.outlineSwitch);
    end
end
save(fullfile(scratch,'pruneLadderW046.mat'),'ladder','shapes','distances','focalPixels','tauFractions');

% ---------- figures ----------
% Figure 1: the ladder for three shapes
galleryShapes = {'pedestrian','horse','tree'};
showTau = [0 0.02 0.08 0.16];
fh = figure('Visible','off','Units','inches','Position',[1 1 6 4.6],'Name','Claude: W046 ladder');
tl = tiledlayout(fh,numel(galleryShapes),numel(showTau),'TileSpacing','tight','Padding','compact');
for g = 1:numel(galleryShapes)
    s = find(strcmp({shapes.name},galleryShapes{g}));
    v = shapes(s).vertices;
    for t = showTau
        ah = nexttile(tl); hold(ah,'on'); axis(ah,'equal'); axis(ah,'off');
        k = find(strcmp({ladder.shape},galleryShapes{g}) & abs([ladder.tauFraction]-t)<1e-9);
        plot(ah, v(:,1), v(:,2), '-', 'Color',[0.2 0.2 0.2], 'LineWidth',0.6);
        plot(ah, ladder(k).skelPoly, 'FaceColor',[0 0.45 0.74], 'FaceAlpha',0.45, 'EdgeColor',[0 0.3 0.6], 'LineWidth',0.4);
        title(ah, sprintf('\\tau = %.0f%%: %d arcs, %d corners', 100*t, ladder(k).keptArcs, ladder(k).skelCorners), 'FontSize',6);
    end
end
title(tl,'Skeleton pruned by significance \tau (share of the shape''s size), expanded back (blue) over the outline','FontSize',8);
exportgraphics(fh, fullfile(imageFolder,'VSkel_research_prune_ladder.png'), 'Resolution',300);
close(fh);

% Figure 2: corners needed against the distance from which it is
% indistinguishable (1 pixel), skeleton ladder and outline ladder
fh = figure('Visible','off','Units','inches','Position',[1 1 6 4],'Name','Claude: W046 tradeoff');
ah = axes(fh); hold(ah,'on'); grid(ah,'on');
colours = lines(numel(shapes));
for s = 1:numel(shapes)
    k = find(strcmp({ladder.shape},shapes(s).name));
    xs = [ladder(k).skelSwitch]; ys = [ladder(k).skelCorners];
    xo = [ladder(k).outlineSwitch]; yo = [ladder(k).outlineCorners];
    xs(isinf(xs)) = NaN; xo(isinf(xo)) = NaN;
    plot(ah, xs, ys, '-o', 'Color',colours(s,:), 'MarkerSize',3, 'DisplayName',[shapes(s).name ' (skeleton)']);
    plot(ah, xo, yo, '--s', 'Color',colours(s,:), 'MarkerSize',3, 'DisplayName',[shapes(s).name ' (outline)']);
end
set(ah,'XScale','log'); xlim(ah,[5 300]);
xlabel(ah,'Distance from which it differs by 1 pixel or less (m)','FontSize',8);
ylabel(ah,'Corners to draw','FontSize',8);
legend(ah,'Location','eastoutside','FontSize',5.5);
title(ah,'Skeleton ladder (solid) against simplified outline (dashed)','FontSize',8);
exportgraphics(fh, fullfile(imageFolder,'VSkel_research_prune_tradeoff.png'), 'Resolution',300);
close(fh);
fprintf(fid,'%s done\n',char(datetime('now','Format','yyyy-MM-dd HH:mm')));
end

%% Functions follow
function [arcs, arcOfEdge] = fcn_INTERNAL_arcs(nodes, edges)
% Joins the straight pieces into arcs: chains through nodes that have
% exactly two pieces. arcs(a).edges, .ends (two node rows)
Nn = size(nodes,1); E = size(edges,1);
degree = accumarray([edges(:,1); edges(:,2)], 1, [Nn 1]);
adj = cell(Nn,1);
for e = 1:E
    adj{edges(e,1)}(end+1) = e; adj{edges(e,2)}(end+1) = e;
end
arcOfEdge = zeros(E,1); arcs = struct('edges',{},'ends',{},'length',{});
for e0 = 1:E
    if arcOfEdge(e0), continue, end
    a = numel(arcs)+1; arcOfEdge(e0) = a; chain = e0;
    ends = edges(e0,1:2);
    for side = 1:2
        node = ends(side); prevEdge = e0;
        while degree(node)==2
            nextEdge = adj{node}(adj{node}~=prevEdge);
            if isempty(nextEdge) || arcOfEdge(nextEdge(1)), break, end
            nextEdge = nextEdge(1); arcOfEdge(nextEdge) = a; chain(end+1) = nextEdge; %#ok<AGROW>
            other = edges(nextEdge,1:2); node = other(other~=node);
            if isempty(node), node = other(1); end
            prevEdge = nextEdge;
        end
        ends(side) = node;
    end
    arcs(a).edges = chain; arcs(a).ends = ends;
    arcs(a).length = sum(vecnorm(nodes(edges(chain,1),:) - nodes(edges(chain,2),:),2,2));
end
end

function kept = fcn_INTERNAL_pruneBySignificance(arcs, nodes, radius, tau)
% Repeatedly removes dead-end arcs whose length minus the rise of their
% radius is below tau. An arc's length is the sum of its pieces' lengths
% (from the node positions along its chain, approximated by its ends'
% path: the pieces are straight, so the chain length is used).
A = numel(arcs); kept = true(A,1);
if tau<=0, return, end
Nn = size(nodes,1);
arcLength = zeros(A,1);
% length of each arc: walk its pieces (each piece joins two nodes)
for a = 1:A
    arcLength(a) = arcs(a).length;
end
changed = true;
while changed
    changed = false;
    deg = zeros(Nn,1);
    for a = find(kept)'
        deg(arcs(a).ends) = deg(arcs(a).ends) + 1;
    end
    if sum(kept)<=1, break, end
    toRemove = false(A,1);
    for a = find(kept)'
        e = arcs(a).ends;
        if e(1)==e(2), continue, end
        if deg(e(1))==1 && deg(e(2))==1, continue, end      % the last arc: keep
        if deg(e(1))==1, leaf = e(1); junction = e(2);
        elseif deg(e(2))==1, leaf = e(2); junction = e(1);
        else, continue
        end
        significance = arcLength(a) - (radius(junction) - radius(leaf));
        if significance < tau, toRemove(a) = true; end
    end
    if any(toRemove) && sum(kept & ~toRemove)>=1
        kept(toRemove) = false; changed = true;
    end
end
end

function d = fcn_INTERNAL_distToBoundary(points, v)
d = inf(size(points,1),1);
for i = 1:size(v,1)-1
    A = v(i,:); B = v(i+1,:); AB = B - A;
    t = max(0, min(1, ((points - A)*AB')/max(AB*AB',eps)));
    d = min(d, vecnorm(points - (A + t*AB),2,2));
end
end

function rebuilt = fcn_INTERNAL_expand(nodes, edges, circleSides)
theta = linspace(0,2*pi,circleSides+1)'; theta(end) = [];
pieces = polyshape.empty;
for e = 1:size(edges,1)
    A = nodes(edges(e,1),:); B = nodes(edges(e,2),:);
    rA = max(edges(e,3),0); rB = max(edges(e,4),0);
    pts = unique(round([A + rA*[cos(theta) sin(theta)]; B + rB*[cos(theta) sin(theta)]],12),'rows');
    if size(pts,1)<3 || rank(pts - mean(pts,1))<2, continue, end
    h = convhull(pts);
    pieces(end+1) = polyshape(pts(h(1:end-1),:)); %#ok<AGROW>
end
rebuilt = union(pieces);
end

function out = fcn_INTERNAL_simplify(shape, tolerance)
out = polyshape();
for b = 1:numboundaries(shape)
    [x, y] = boundary(shape, b);
    p = reducepoly([x y], tolerance/max(range([x; y])));
    if size(p,1)>=3
        q = polyshape(p);
        if ishole(shape,b), out = subtract(out, q); else, out = union(out, q); end
    end
end
end

function n = fcn_INTERNAL_countCorners(shape)
n = size(shape.Vertices,1) - sum(isnan(shape.Vertices(:,1)));
end

function diffPixels = fcn_INTERNAL_pixelDifference(shapeA, shapeB, D, f, ss)
[ctrX, ctrY] = centroid(shapeA);
projA = fcn_INTERNAL_project(shapeA, ctrX, ctrY, D, f);
projB = fcn_INTERNAL_project(shapeB, ctrX, ctrY, D, f);
allPts = [projA.Vertices; projB.Vertices];
lo = floor(min(allPts,[],1)) - 2; hi = ceil(max(allPts,[],1)) + 2;
imgA = fcn_INTERNAL_rasterize(projA, lo, hi, ss);
imgB = fcn_INTERNAL_rasterize(projB, lo, hi, ss);
diffPixels = sum(abs(imgA(:) - imgB(:)));
end

function proj = fcn_INTERNAL_project(shape, cx, cy, D, f)
proj = polyshape();
for b = 1:numboundaries(shape)
    [x, y] = boundary(shape, b);
    q = polyshape(f*(x-cx)/D, -f*(y-cy)/D, 'Simplify', false);
    if ishole(shape,b), proj = subtract(proj, q); else, proj = union(proj, q); end
end
end

function img = fcn_INTERNAL_rasterize(proj, lo, hi, ss)
W = (hi(1)-lo(1))*ss; H = (hi(2)-lo(2))*ss;
mask = false(H, W);
for b = 1:numboundaries(proj)
    [x, y] = boundary(proj, b);
    m = poly2mask((x-lo(1))*ss + 0.5, (y-lo(2))*ss + 0.5, H, W);
    if ishole(proj,b), mask = mask & ~m; else, mask = mask | m; end
end
img = squeeze(mean(mean(reshape(double(mask), ss, H/ss, ss, W/ss), 1), 3));
end

function Dswitch = fcn_INTERNAL_firstStaysBelow(distances, values, limit)
ok = values <= limit;
lastBad = find(~ok, 1, 'last');
if isempty(lastBad), Dswitch = distances(1);
elseif lastBad==numel(distances), Dswitch = Inf;
else, Dswitch = distances(lastBad+1);
end
end
