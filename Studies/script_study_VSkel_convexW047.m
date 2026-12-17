% script_study_VSkel_convexW047.m
% A research study of 2026-12-16 (drafted with Claude), moved into the repo
% on 2026-12-17 (Q172 A, D069) so it can be rerun: see Studies/README.md.
% Not on the path. Run from MATLAB with run('<repo>/Studies/script_study_VSkel_convexW047.m').
studyRun_main();
function studyRun_main()
% W047 (drafted with Claude, 2026-12-16): do the lines the skeleton draws
% from inward (reflex) corners mark where to cut a shape into convex
% pieces, and can the pieces' skeletons be glued back into the whole one?
% 1) Cut: from each reflex corner, along its skeleton path's first
%    stretch, which is the corner's angle bisector, straight on to the
%    outline (cuts made one after another, each inside the piece that
%    holds the corner). Count the pieces and check they are convex.
% 2) How much of each cut lies on the whole shape's skeleton.
% 3) Glue: the shape at cut t from the pieces, two ways, against the
%    whole shape's own outline at t (area of the difference):
%    (a) each piece's own skeleton (its cut edges move like walls);
%    (b) "real walls only": each piece clipped by the moved half-planes of
%        its real walls (edges on the original outline); cut edges stay.
% 4) The check of rule (b) with cuts made along the whole skeleton's own
%    paths (from each reflex corner through the skeleton graph to the
%    nearest outline corner), where pieces are unions of skeleton faces.
% Writes convexW047.txt and figures into the repo's Images/.
scratch  = fullfile(tempdir,'VSkel_Studies'); % results (.txt, .mat) go here
if ~isfolder(scratch), mkdir(scratch); end
repoRoot = fileparts(fileparts(mfilename('fullpath'))); % this file is in <repo>/Studies
imageFolder = fullfile(repoRoot,'Images');
cd(repoRoot);
evalc('evalin(''base'',''run(''''script_demo_VSkel.m'''')'')');
addpath(fileparts(mfilename('fullpath'))); % the study helpers in Studies/
fid = fopen(fullfile(scratch,'convexW047.txt'),'w','n','UTF-8');
cleanupObj = onCleanup(@() fclose('all')); %#ok<NASGU>
fprintf(fid,'%s\n',char(datetime('now','Format','yyyy-MM-dd HH:mm')));
warningState = warning('off','all');
restoreWarnings = onCleanup(@() warning(warningState)); %#ok<NASGU>

drawn = fcn_VSkel_studyDrawnShapes();
shapes = struct('name',{drawn.name},'vertices',{drawn.vertices});
for name = {'L, unequal widths','T','U','plus','comb','two rooms','two rooms, neck off center','three rooms', ...
        'star, four tips inward','hard non-convex','showcase floor plan','single bush','random star'}
    loops = fcn_VSkel_loadTestShape(name{1});
    shapes(end+1) = struct('name',name{1},'vertices',loops{1}); %#ok<AGROW>
end
tFractions = [0.1 0.25 0.5 0.75];
res = struct([]);
for s = 1:numel(shapes)
    v = fcn_INTERNAL_clean(shapes(s).vertices);
    [~, cuts, skel] = evalc('fcn_VSkel_polytopeFindVertexSkeleton([v; v(1,:)], -1)');
    stored = fcn_VSkel_storeSkeleton(cuts, skel, FigNum=-1);
    [nodes, edges] = fcn_VSkel_pruneVertexSkeleton(cuts, skel, Levels=0, FigNum=-1);
    reflex = find(fcn_INTERNAL_isReflex(v));
    r = struct('shape',shapes(s).name,'corners',size(v,1),'reflex',numel(reflex));
    % 1) bisector cuts
    [piecesB, cutSegs] = fcn_INTERNAL_bisectorCuts(v, reflex);
    r.piecesBisector = numel(piecesB);
    r.allConvex = all(cellfun(@(p) ~any(fcn_INTERNAL_isReflex(p)), piecesB));
    r.lowerBound = ceil(numel(reflex)/2)+1;   % no convex split can do better (Chazelle)
    % 2) share of each cut lying on the whole skeleton (within 1e-6 of size)
    sizeShape = max(range(v,1));
    onSkel = 0; total = 0;
    for c = 1:size(cutSegs,1)
        [a, b] = fcn_INTERNAL_lengthOnSkeleton(cutSegs(c,1:2), cutSegs(c,3:4), nodes, edges, 1e-6*sizeShape);
        onSkel = onSkel + a; total = total + b;
    end
    r.cutShareOnSkeleton = onSkel/max(total,eps);
    % 4) cuts along the whole skeleton's paths
    piecesS = fcn_INTERNAL_skeletonPathCuts(v, reflex, nodes, edges);
    r.piecesSkeletonPath = numel(piecesS);
    r.skeletonPiecesConvex = sum(cellfun(@(p) ~any(fcn_INTERNAL_isReflex(p)), piecesS));
    % 3) gluing errors at several cuts
    r.errNaive = nan(1,numel(tFractions)); r.errRealWalls = r.errNaive; r.errSkelPath = r.errNaive;
    for k = 1:numel(tFractions)
        t = tFractions(k)*cuts(end);
        wholeAtT = fcn_INTERNAL_toPoly(fcn_VSkel_shapeAtCut(stored, t, FigNum=-1));
        A0 = area(polyshape(v));
        r.errNaive(k)     = area(xor(wholeAtT, fcn_INTERNAL_glueNaive(piecesB, t)))/A0;
        r.errRealWalls(k) = area(xor(wholeAtT, fcn_INTERNAL_glueRealWalls(piecesB, v, t)))/A0;
        r.errSkelPath(k)  = area(xor(wholeAtT, fcn_INTERNAL_glueRealWalls(piecesS, v, t)))/A0;
    end
    res = [res r]; %#ok<AGROW>
    fprintf(fid,'%-28s corners %3d reflex %3d | bisector cuts: %3d pieces (lower bound %3d), all convex %d, cut length on skeleton %5.1f%% | skeleton-path cuts: %3d pieces, %3d convex\n', ...
        r.shape, r.corners, r.reflex, r.piecesBisector, r.lowerBound, r.allConvex, 100*r.cutShareOnSkeleton, r.piecesSkeletonPath, r.skeletonPiecesConvex);
    fprintf(fid,'      glue error (area of difference / shape area) at t = %s of the final cut: naive %s | real walls %s | real walls on skeleton-path pieces %s\n', ...
        mat2str(tFractions), mat2str(100*r.errNaive,3), mat2str(100*r.errRealWalls,3), mat2str(100*r.errSkelPath,3));
    shapes(s).piecesB = piecesB; shapes(s).piecesS = piecesS; shapes(s).cutSegs = cutSegs;
    shapes(s).cuts = cuts; shapes(s).stored = stored; shapes(s).clean = v; shapes(s).nodes = nodes; shapes(s).edges = edges;
end
save(fullfile(scratch,'convexW047.mat'),'res','tFractions');

% Figure 1: bisector cuts and skeleton on six shapes
gal = {'pedestrian','horse','tree','dog','showcase floor plan','L, unequal widths'};
fh = figure('Visible','off','Units','inches','Position',[1 1 6 4.2],'Name','Claude: W047 cuts');
tl = tiledlayout(fh,2,3,'TileSpacing','compact','Padding','compact');
for g = 1:numel(gal)
    s = find(strcmp({shapes.name},gal{g}));
    ah = nexttile(tl); hold(ah,'on'); axis(ah,'equal'); axis(ah,'off');
    colours = lines(numel(shapes(s).piecesB));
    for p = 1:numel(shapes(s).piecesB)
        P = shapes(s).piecesB{p};
        fill(ah, P(:,1), P(:,2), colours(p,:), 'FaceAlpha',0.35, 'EdgeColor','none');
    end
    E = shapes(s).edges; N = shapes(s).nodes;
    plot(ah, [N(E(:,1),1) N(E(:,2),1)]', [N(E(:,1),2) N(E(:,2),2)]', '-', 'Color',[0.5 0.5 0.5], 'LineWidth',0.3);
    C = shapes(s).cutSegs;
    plot(ah, C(:,[1 3])', C(:,[2 4])', '-', 'Color',[0.8 0 0], 'LineWidth',1);
    v = shapes(s).clean; plot(ah, v([1:end 1],1), v([1:end 1],2), 'k-', 'LineWidth',0.6);
    k = find(strcmp({res.shape},gal{g}));
    title(ah, sprintf('%s: %d pieces, glue err %.1f%%', gal{g}, res(k).piecesBisector, 100*res(k).errRealWalls(2)), 'FontSize',6.5, 'Interpreter','none');
end
title(tl,'Cuts along reflex corners'' bisectors (red), convex pieces (colours), whole skeleton (grey)','FontSize',8);
exportgraphics(fh, fullfile(imageFolder,'VSkel_research_convex_cuts.png'), 'Resolution',300);
close(fh);

% Figure 2: glue error of the three ways, all shapes, at t = 0.25 and 0.5
fh = figure('Visible','off','Units','inches','Position',[1 1 6 3.4],'Name','Claude: W047 glue');
ah = axes(fh); hold(ah,'on'); grid(ah,'on');
M = [arrayfun(@(x) x.errNaive(2), res); arrayfun(@(x) x.errRealWalls(2), res)]'*100;
M(M<1e-6) = 1e-6;   % exact (0 or rounding): drawn at the floor of the axis
bar(ah, M); set(ah,'YScale','log'); ylim(ah,[1e-6 100]);
set(ah,'XTick',1:numel(res),'XTickLabel',{res.shape},'XTickLabelRotation',60,'FontSize',6);
ylabel(ah,'Glue error, % of area (t = 1/4 of final cut)','FontSize',7);
legend(ah,{'each piece''s own skeleton (cut edges move)','real walls only (cut edges stay)'},'FontSize',6,'Location','northoutside','Orientation','horizontal');
exportgraphics(fh, fullfile(imageFolder,'VSkel_research_convex_glue.png'), 'Resolution',300);
close(fh);
fprintf(fid,'%s done\n',char(datetime('now','Format','yyyy-MM-dd HH:mm')));
end

%% Functions follow
function v = fcn_INTERNAL_clean(v)
% Open, counter-clockwise, no repeated or straight-through corners
if isequal(v(1,:),v(end,:)), v = v(1:end-1,:); end
ps = polyshape(v); [x,y] = boundary(ps,1); v = [x(1:end-1) y(1:end-1)];
x = v(:,1); y = v(:,2);
if sum(x.*circshift(y,-1)-circshift(x,-1).*y)<0, v = flipud(v); end
keep = true(size(v,1),1);
for i = 1:size(v,1)
    a = v(mod(i-2,end)+1,:); b = v(i,:); c = v(mod(i,end)+1,:);
    if abs((b(1)-a(1))*(c(2)-a(2)) - (b(2)-a(2))*(c(1)-a(1))) < 1e-12*max(range(v,1))^2, keep(i) = false; end
end
v = v(keep,:);
end

function flag = fcn_INTERNAL_isReflex(v)
% Reflex corners of an open counter-clockwise loop
if isequal(v(1,:),v(end,:)), v = v(1:end-1,:); end
prev = circshift(v,1); next = circshift(v,-1);
cr = (v(:,1)-prev(:,1)).*(next(:,2)-v(:,2)) - (v(:,2)-prev(:,2)).*(next(:,1)-v(:,1));
flag = cr < -1e-12*max(range(v,1))^2;
end

function [pieces, cutSegs] = fcn_INTERNAL_bisectorCuts(v, reflexIdx)
% Cuts one after another: each reflex corner's bisector, inside the piece
% holding it, to the first outline point it meets
pieces = {v}; cutSegs = zeros(0,4);
for r = reflexIdx'
    corner = v(r,:);
    for p = 1:numel(pieces)
        P = pieces{p};
        j = find(vecnorm(P - corner,2,2) < 1e-12, 1);
        if isempty(j), continue, end
        flags = fcn_INTERNAL_isReflex(P);
        if ~flags(j), break, end           % already resolved by an earlier cut
        n = size(P,1);
        u1 = P(mod(j-2,n)+1,:) - corner; u1 = u1/norm(u1);
        u2 = P(mod(j,n)+1,:) - corner;   u2 = u2/norm(u2);
        d = -(u1+u2); if norm(d)<1e-12, d = [-u1(2) u1(1)]; end
        d = d/norm(d);
        [hit, edgeIdx] = fcn_INTERNAL_rayHit(P, j, d);
        if isempty(hit), break, end
        [A, B] = fcn_INTERNAL_split(P, j, hit, edgeIdx);
        pieces(p) = []; pieces = [pieces {A, B}]; %#ok<AGROW>
        cutSegs(end+1,:) = [corner hit]; %#ok<AGROW>
        break
    end
end
end

function [hit, edgeIdx] = fcn_INTERNAL_rayHit(P, j, d)
% First point where the ray from corner j along d meets an edge of P
% (not the two edges at j)
n = size(P,1); o = P(j,:); best = inf; hit = []; edgeIdx = [];
for e = 1:n
    if e==j || mod(e,n)+1==j, continue, end
    a = P(e,:); b = P(mod(e,n)+1,:);
    M = [d(:) -(b(:)-a(:))];
    if abs(det(M))<1e-14, continue, end
    st = M\(a(:)-o(:));
    if st(1)>1e-10 && st(2)>=-1e-12 && st(2)<=1+1e-12 && st(1)<best
        best = st(1); hit = o + st(1)*d; edgeIdx = e;
    end
end
end

function [A, B] = fcn_INTERNAL_split(P, j, hit, e)
% Splits loop P along the segment from corner j to the point hit on edge e
n = size(P,1);
idx = @(k) mod(k-1,n)+1;
% walk forward from j to e (inclusive of e's start), then hit
A = P(j,:); k = j;
while k ~= e, k = idx(k+1); A(end+1,:) = P(k,:); end %#ok<AGROW>
A(end+1,:) = hit;
% from hit, walk forward from e+1 back to j
B = hit; k = idx(e+1);
while k ~= j, B(end+1,:) = P(k,:); k = idx(k+1); end %#ok<AGROW>
B(end+1,:) = P(j,:);
A = fcn_INTERNAL_dedupe(A); B = fcn_INTERNAL_dedupe(B);
end

function P = fcn_INTERNAL_dedupe(P)
keep = [true; vecnorm(diff(P),2,2) > 1e-12];
P = P(keep,:);
if size(P,1)>1 && norm(P(1,:)-P(end,:))<1e-12, P = P(1:end-1,:); end
end

function [onLen, totalLen] = fcn_INTERNAL_lengthOnSkeleton(a, b, nodes, edges, tol)
% Length of segment ab that lies along skeleton pieces (sampled)
Ns = 200; tt = linspace(0,1,Ns)'; pts = a + tt*(b-a);
dmin = inf(Ns,1);
for e = 1:size(edges,1)
    p = nodes(edges(e,1),:); q = nodes(edges(e,2),:); pq = q-p;
    s = max(0,min(1,((pts-p)*pq')/max(pq*pq',eps)));
    dmin = min(dmin, vecnorm(pts - (p + s*pq),2,2));
end
totalLen = norm(b-a); onLen = totalLen*mean(dmin<=tol*100);
end

function pieces = fcn_INTERNAL_skeletonPathCuts(v, reflexIdx, nodes, edges)
% From each reflex corner, the shortest path through the skeleton graph
% to another outline corner; the polygon is cut along these paths
G = graph(edges(:,1), edges(:,2), vecnorm(nodes(edges(:,1),:)-nodes(edges(:,2),:),2,2));
G = simplify(G);
cornerNode = zeros(size(v,1),1);
for i = 1:size(v,1)
    [dm, k] = min(vecnorm(nodes - v(i,:),2,2));
    if dm < 1e-9*max(range(v,1)), cornerNode(i) = k; end
end
region = polyshape(v);
pieces = {v};
for r = reflexIdx'
    if cornerNode(r)==0, continue, end
    others = cornerNode(cornerNode>0 & (1:numel(cornerNode))'~=r);
    D = distances(G, cornerNode(r), others);
    [~, kbest] = min(D);
    path = shortestpath(G, cornerNode(r), others(kbest));
    line = nodes(path,:);
    % split every piece the path crosses, using a thin buffer around it
    cutter = polybuffer(line, 'lines', 1e-9*max(range(v,1)));
    newPieces = {};
    for p = 1:numel(pieces)
        rest = subtract(polyshape(pieces{p}), cutter);
        for q = 1:rest.NumRegions
            reg = regions(rest); [x,y] = boundary(reg(q),1);
            newPieces{end+1} = [x(1:end-1) y(1:end-1)]; %#ok<AGROW>
        end
    end
    pieces = newPieces;
end
% tidy each piece: counter-clockwise, no straight-through corners
for p = 1:numel(pieces), pieces{p} = fcn_INTERNAL_clean(pieces{p}); end
if isempty(pieces), pieces = {v}; end %#ok<NASGU>
unused = region; %#ok<NASGU>
end

function ps = fcn_INTERNAL_toPoly(outline)
% Closed loops with NaN rows to a polyshape
if isempty(outline), ps = polyshape(); return, end
ps = polyshape(outline(:,1), outline(:,2));
end

function out = fcn_INTERNAL_glueNaive(pieces, t)
% Each piece's own skeleton (its cut edges move like walls) at cut t
out = polyshape();
for p = 1:numel(pieces)
    P = pieces{p};
    try
        [~, c, sk] = evalc('fcn_VSkel_polytopeFindVertexSkeleton([P; P(1,:)], -1)');
        st = fcn_VSkel_storeSkeleton(c, sk, FigNum=-1);
        out = union(out, fcn_INTERNAL_toPoly(fcn_VSkel_shapeAtCut(st, t, FigNum=-1)));
    catch
    end
end
end

function out = fcn_INTERNAL_glueRealWalls(pieces, v, t)
% Each piece clipped by the moved half-planes of its real walls (edges on
% the original outline v); cut edges do not move
out = polyshape();
sizeShape = max(range(v,1)); big = 10*sizeShape;
for p = 1:numel(pieces)
    P = pieces{p}; shape = polyshape(P);
    n = size(P,1);
    for e = 1:n
        a = P(e,:); b = P(mod(e,n)+1,:);
        if ~fcn_INTERNAL_onOutline(a, b, v, 1e-9*sizeShape), continue, end
        dir = (b-a)/norm(b-a); inward = [-dir(2) dir(1)];      % counter-clockwise: inside is to the left
        a2 = a + t*inward;
        half = polyshape([a2 - big*dir; a2 + big*dir; a2 + big*dir + big*inward; a2 - big*dir + big*inward]);
        shape = intersect(shape, half);
    end
    out = union(out, shape);
end
end

function flag = fcn_INTERNAL_onOutline(a, b, v, tol)
% True if segment ab lies on one edge of the outline v
n = size(v,1); flag = false;
for e = 1:n
    p = v(e,:); q = v(mod(e,n)+1,:); pq = q-p; L = norm(pq);
    da = abs((a(1)-p(1))*pq(2) - (a(2)-p(2))*pq(1))/L;
    db = abs((b(1)-p(1))*pq(2) - (b(2)-p(2))*pq(1))/L;
    if da<tol && db<tol
        sa = dot(a-p,pq)/L^2; sb = dot(b-p,pq)/L^2;
        if min(sa,sb) > -1e-9 && max(sa,sb) < 1+1e-9, flag = true; return, end
    end
end
end
