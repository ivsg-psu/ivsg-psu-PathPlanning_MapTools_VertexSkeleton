% script_study_VSkel_pruneW046.m
% A research study of 2026-12-16 (drafted with Claude), moved into the repo
% on 2026-12-17 (Q172 A, D069) so it can be rerun: see Studies/README.md.
% Not on the path. Run from MATLAB with run('<repo>/Studies/script_study_VSkel_pruneW046.m').
studyRun_main();
function studyRun_main()
% W046 (drafted with Claude, 2026-12-16): pruned skeletons, expanded back,
% as simpler shapes for objects seen from far away.
% For each shape: the skeleton as a graph (fcn_VSkel_pruneVertexSkeleton),
% pruned 0, 1, 2, ... levels. Each kept path is expanded back by its own
% clearance (the cut at each of its points, which is the distance to the
% walls): a circle of that radius swept along the path. With nothing
% pruned this rebuilds the shape (checked below); pruning removes detail.
% Then the shape and each simplified shape are drawn as a flat cutout in
% front of a pinhole camera at distances from 5 to 300 m, and the pixels
% that differ are counted (4 x 4 supersampling, so partly covered pixels
% count partly).
% Writes pruneW046.txt, pruneW046.mat and figures into the repo's Images/.
scratch  = fullfile(tempdir,'VSkel_Studies'); % results (.txt, .mat) go here
if ~isfolder(scratch), mkdir(scratch); end
repoRoot = fileparts(fileparts(mfilename('fullpath'))); % this file is in <repo>/Studies
imageFolder = fullfile(repoRoot,'Images');
cd(repoRoot);
evalc('evalin(''base'',''run(''''script_demo_VSkel.m'''')'')');
addpath(fileparts(mfilename('fullpath'))); % the study helpers in Studies/
fid = fopen(fullfile(scratch,'pruneW046.txt'),'w','n','UTF-8');
cleanupObj = onCleanup(@() fclose('all')); %#ok<NASGU>
fprintf(fid,'%s\n',char(datetime('now','Format','yyyy-MM-dd HH:mm')));
warningState = warning('off','all');
restoreWarnings = onCleanup(@() warning(warningState)); %#ok<NASGU>

% ---------- EDIT HERE: camera and sizes ----------
focalPixels = 800;                 % pinhole focal length in pixels (about 44 deg across 640 px)
distances = logspace(log10(5), log10(300), 30);   % metres from the camera
supersample = 4;                   % sub-pixels per pixel side
circleSides = 64;                  % sides of each swept circle
maxLevels = 8;
yawDegrees = [0 50];               % the cutout facing the camera, and turned 50 deg
% ---------- end of EDIT HERE ----------

drawn = fcn_VSkel_studyDrawnShapes();
shapes = struct('name',{drawn.name},'vertices',{drawn.vertices});
bush = fcn_VSkel_loadTestShape('single bush');
shapes(end+1) = struct('name','single bush (traced)','vertices',bush{1});

results = struct([]);
for s = 1:numel(shapes)
    v = shapes(s).vertices;
    original = polyshape(v(1:end-1,:));
    sizeShape = max(range(v,1));
    [~, cuts, skel] = evalc('fcn_VSkel_polytopeFindVertexSkeleton(v, -1)');
    fprintf(1,'%s: %d corners, %d depths\n', shapes(s).name, size(v,1)-1, numel(cuts));
    for L = 0:maxLevels
        [nodes, edges, kept] = fcn_VSkel_pruneVertexSkeleton(cuts, skel, Levels=L, FigNum=-1);
        if ~any(kept), break, end
        % The radius at each node: its cut, but never more than its true
        % distance to the outline. After two parallel walls meet, the
        % library's cut keeps growing along the line segment it leaves
        % (a 4 x 1 rectangle ends at cut 2, though its centre is 0.5 from
        % the walls; clearanceW046.txt, B034), so the cut alone would
        % bulge out past the outline.
        trueDist = fcn_INTERNAL_distToBoundary(nodes, v);
        keptEdgesRadius = edges(kept,:);
        keptEdgesRadius(:,3) = min(keptEdgesRadius(:,3), trueDist(keptEdgesRadius(:,1)));
        keptEdgesRadius(:,4) = min(keptEdgesRadius(:,4), trueDist(keptEdgesRadius(:,2)));
        rebuilt = fcn_INTERNAL_expand(nodes, keptEdgesRadius, circleSides);
        r = struct();
        r.shape = shapes(s).name; r.level = L;
        r.keptEdges = sum(kept); r.allEdges = numel(kept);
        usedNodes = unique(edges(kept,1:2));
        r.keptNodes = numel(usedNodes);
        r.originalCorners = size(v,1)-1;
        r.areaRatio = area(rebuilt)/area(original);
        r.missingFraction = area(subtract(original, rebuilt))/area(original);
        r.extraFraction   = area(subtract(rebuilt, original))/area(original);
        simplified = fcn_INTERNAL_simplify(rebuilt, 0.005*sizeShape);
        r.simplifiedCorners = size(simplified.Vertices,1) - sum(isnan(simplified.Vertices(:,1)));
        r.rebuilt = rebuilt;
        % Pixels that differ, at each distance and turn
        r.diffPixels = zeros(numel(yawDegrees), numel(distances));
        r.objectPixels = zeros(numel(yawDegrees), numel(distances));
        for y = 1:numel(yawDegrees)
            for d = 1:numel(distances)
                [r.diffPixels(y,d), r.objectPixels(y,d)] = fcn_INTERNAL_pixelDifference(original, rebuilt, distances(d), yawDegrees(y), focalPixels, supersample);
            end
        end
        % Nearest distance from which the difference stays at or under 1
        % pixel, and under 1% of the object's pixels
        r.switchOnePixel = fcn_INTERNAL_firstStaysBelow(distances, r.diffPixels(1,:), 1);
        r.switchOnePercent = fcn_INTERNAL_firstStaysBelow(distances, r.diffPixels(1,:)./max(r.objectPixels(1,:),eps), 0.01);
        r.switchOnePixelTurned = fcn_INTERNAL_firstStaysBelow(distances, r.diffPixels(2,:), 1);
        results = [results r]; %#ok<AGROW>
        fprintf(fid,'%-22s L%d edges %4d/%4d nodes %4d corners orig %3d simplified %4d | area %.3f missing %5.2f%% extra %5.2f%% | 1 px from %6.1f m (turned %6.1f m), 1%% from %6.1f m\n', ...
            r.shape, L, r.keptEdges, r.allEdges, r.keptNodes, r.originalCorners, r.simplifiedCorners, r.areaRatio, 100*r.missingFraction, 100*r.extraFraction, ...
            r.switchOnePixel, r.switchOnePixelTurned, r.switchOnePercent);
    end
end
save(fullfile(scratch,'pruneW046.mat'),'results','shapes','distances','yawDegrees','focalPixels');

% ---------- figures ----------
% Figure 1: three shapes rebuilt at levels 0-3
galleryShapes = {'pedestrian','horse','tree'};
fh = figure('Visible','off','Units','inches','Position',[1 1 6 4.6],'Name','Claude: W046 gallery');
tl = tiledlayout(fh,numel(galleryShapes),4,'TileSpacing','tight','Padding','compact');
for g = 1:numel(galleryShapes)
    s = find(strcmp({shapes.name},galleryShapes{g}));
    v = shapes(s).vertices;
    for L = 0:3
        ah = nexttile(tl); hold(ah,'on'); axis(ah,'equal'); axis(ah,'off');
        k = find(strcmp({results.shape},galleryShapes{g}) & [results.level]==L);
        plot(ah, v(:,1), v(:,2), '-', 'Color',[0.2 0.2 0.2], 'LineWidth',0.6);
        if ~isempty(k)
            plot(ah, results(k).rebuilt, 'FaceColor',[0 0.45 0.74], 'FaceAlpha',0.45, 'EdgeColor','none');
            title(ah, sprintf('%s L%d: %d edges', galleryShapes{g}, L, results(k).keptEdges), 'FontSize',6, 'Interpreter','none');
        else
            title(ah, sprintf('%s L%d: nothing left', galleryShapes{g}, L), 'FontSize',6, 'Interpreter','none');
        end
    end
end
title(tl,'Outline (black) and the pruned skeleton expanded back (blue), levels 0 to 3','FontSize',8);
exportgraphics(fh, fullfile(imageFolder,'VSkel_research_prune_gallery.png'), 'Resolution',300);
close(fh);

% Figure 2: pixel difference against distance, pedestrian, each level
fh = figure('Visible','off','Units','inches','Position',[1 1 6 4],'Name','Claude: W046 pixels');
ah = axes(fh); hold(ah,'on'); grid(ah,'on');
k = find(strcmp({results.shape},'pedestrian'));
colours = parula(numel(k)+1);
for j = 1:numel(k)
    loglog(ah, distances, max(results(k(j)).diffPixels(1,:),1e-3), '-o', 'Color',colours(j,:), 'MarkerSize',3, ...
        'DisplayName',sprintf('level %d (%d edges)', results(k(j)).level, results(k(j)).keptEdges));
end
set(ah,'XScale','log','YScale','log'); ylim(ah,[1e-2 1e4]);
yline(ah,1,'--k','1 pixel','HandleVisibility','off');
xlabel(ah,'Distance from the camera (m)'); ylabel(ah,'Pixels that differ from the full outline');
legend(ah,'Location','southwest','FontSize',7);
title(ah,sprintf('Pedestrian cutout (1.75 m), camera focal length %d px', focalPixels),'FontSize',9);
exportgraphics(fh, fullfile(imageFolder,'VSkel_research_prune_pixels.png'), 'Resolution',300);
close(fh);

% Figure 3: the pedestrian as the camera sees it, full and level 2, at three distances
fh = figure('Visible','off','Units','inches','Position',[1 1 6 3],'Name','Claude: W046 views');
tl = tiledlayout(fh,2,3,'TileSpacing','tight','Padding','compact');
s = find(strcmp({shapes.name},'pedestrian'));
original = polyshape(shapes(s).vertices(1:end-1,:));
kL2 = find(strcmp({results.shape},'pedestrian') & [results.level]==2);
for row = 1:2
    for D = [10 40 120]
        ah = nexttile(tl);
        if row==1, shape = original; label = 'full'; else, shape = results(kL2).rebuilt; label = 'level 2'; end
        img = fcn_INTERNAL_render(shape, D, 0, focalPixels, supersample);
        imagesc(ah, 1-img); colormap(ah, gray); axis(ah,'image'); axis(ah,'off');
        title(ah, sprintf('%s, %d m (%d px tall)', label, D, round(focalPixels*1.75/D)), 'FontSize',7);
    end
end
exportgraphics(fh, fullfile(imageFolder,'VSkel_research_prune_views.png'), 'Resolution',300);
close(fh);
fprintf(fid,'%s done\n',char(datetime('now','Format','yyyy-MM-dd HH:mm')));
end

%% Functions follow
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

function rebuilt = fcn_INTERNAL_expand(nodes, edges, circleSides)
% Sweeps a circle along each path, its radius the clearance, which changes
% linearly along the path: the convex hull of the two end circles
theta = linspace(0,2*pi,circleSides+1)'; theta(end) = [];
pieces = polyshape.empty;
for e = 1:size(edges,1)
    A = nodes(edges(e,1),:); B = nodes(edges(e,2),:);
    rA = max(edges(e,3),0); rB = max(edges(e,4),0);
    pts = [A + rA*[cos(theta) sin(theta)]; B + rB*[cos(theta) sin(theta)]];
    pts = unique(round(pts,12),'rows');
    if size(pts,1)<3 || rank(pts - mean(pts,1))<2, continue, end
    h = convhull(pts);
    pieces(end+1) = polyshape(pts(h(1:end-1),:)); %#ok<AGROW>
end
rebuilt = union(pieces);
end

function out = fcn_INTERNAL_simplify(shape, tolerance)
% Each boundary simplified with reducepoly, to count the corners a
% renderer would need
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

function [diffPixels, objectPixels] = fcn_INTERNAL_pixelDifference(shapeA, shapeB, D, yawDeg, f, ss)
% Both shapes rendered on the same pixel grid; differing coverage summed
[imgA, imgB] = fcn_INTERNAL_renderPair(shapeA, shapeB, D, yawDeg, f, ss);
diffPixels = sum(abs(imgA(:) - imgB(:)));
objectPixels = sum(imgA(:));
end

function img = fcn_INTERNAL_render(shape, D, yawDeg, f, ss)
[img, ~] = fcn_INTERNAL_renderPair(shape, shape, D, yawDeg, f, ss);
end

function [imgA, imgB] = fcn_INTERNAL_renderPair(shapeA, shapeB, D, yawDeg, f, ss)
% A flat cutout at distance D (its centre on the camera axis), turned by
% yawDeg about its vertical axis, seen by a pinhole camera; image
% coordinates in pixels. Rendered on a common grid around both shapes.
[ctrX, ctrY] = centroid(shapeA);
projA = fcn_INTERNAL_project(shapeA, ctrX, ctrY, D, yawDeg, f);
projB = fcn_INTERNAL_project(shapeB, ctrX, ctrY, D, yawDeg, f);
allPts = [projA.Vertices; projB.Vertices];
lo = floor(min(allPts,[],1)) - 2; hi = ceil(max(allPts,[],1)) + 2;
imgA = fcn_INTERNAL_rasterize(projA, lo, hi, ss);
imgB = fcn_INTERNAL_rasterize(projB, lo, hi, ss);
end

function proj = fcn_INTERNAL_project(shape, cx, cy, D, yawDeg, f)
% Each boundary point (x,y) on the cutout plane: turned about the
% vertical axis, placed at depth D, divided by depth
proj = polyshape();
c = cosd(yawDeg); s = sind(yawDeg);
for b = 1:numboundaries(shape)
    [x, y] = boundary(shape, b);
    X = (x-cx)*c; Z = D + (x-cx)*s; Y = (y-cy);
    u = f*X./Z; w = -f*Y./Z;               % image rows grow downward
    q = polyshape(u, w, 'Simplify', false);
    if ishole(shape,b), proj = subtract(proj, q); else, proj = union(proj, q); end
end
end

function img = fcn_INTERNAL_rasterize(proj, lo, hi, ss)
% Fraction of each pixel covered, by ss x ss supersampling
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
% The nearest distance from which the value stays at or below the limit
% for every larger distance tested (Inf if never)
ok = values <= limit;
lastBad = find(~ok, 1, 'last');
if isempty(lastBad), Dswitch = distances(1);
elseif lastBad==numel(distances), Dswitch = Inf;
else, Dswitch = distances(lastBad+1);
end
end
