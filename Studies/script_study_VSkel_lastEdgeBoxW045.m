% script_study_VSkel_lastEdgeBoxW045.m
% A research study of 2026-12-16 (drafted with Claude), moved into the repo
% on 2026-12-17 (Q172 A, D069) so it can be rerun: see Studies/README.md.
% Not on the path. Run from MATLAB with run('<repo>/Studies/script_study_VSkel_lastEdgeBoxW045.m').
studyRun_main();
function studyRun_main()
% W045 (drafted with Claude, 2026-12-16): is the last surviving edge of the
% vertex skeleton a good major axis for the object's own bounding box?
% Compares, on many shapes, the direction of the last line segment the
% skeleton leaves with (a) the long side of the minimum-area bounding
% rectangle and (b) the principal axis of the shape's area (second moments).
% Writes obbW045.txt, obbW045.mat and two figures into the repo's Images/.
scratch  = fullfile(tempdir,'VSkel_Studies'); % results (.txt, .mat) go here
if ~isfolder(scratch), mkdir(scratch); end
repoRoot = fileparts(fileparts(mfilename('fullpath'))); % this file is in <repo>/Studies
imageFolder = fullfile(repoRoot,'Images');
cd(repoRoot);
evalc('evalin(''base'',''run(''''script_demo_VSkel.m'''')'')');
addpath(fileparts(mfilename('fullpath'))); % the study helpers in Studies/
fid = fopen(fullfile(scratch,'obbW045.txt'),'w','n','UTF-8');
cleanupObj = onCleanup(@() fclose('all')); %#ok<NASGU>
fprintf(fid,'%s\n',char(datetime('now','Format','yyyy-MM-dd HH:mm')));
warningState = warning('off','all');
restoreWarnings = onCleanup(@() warning(warningState)); %#ok<NASGU>

% ---------- the shapes ----------
shapes = struct('name',{},'family',{},'vertices',{});
drawn = fcn_VSkel_studyDrawnShapes();
for k = 1:numel(drawn)
    shapes(end+1) = struct('name',drawn(k).name,'family',"drawn",'vertices',drawn(k).vertices); %#ok<AGROW>
end
testNames = fcn_VSkel_loadTestShape('list');
for k = 1:numel(testNames)
    loops = fcn_VSkel_loadTestShape(testNames{k});
    if numel(loops)==1
        shapes(end+1) = struct('name',testNames{k},'family',"test shape",'vertices',loops{1}); %#ok<AGROW>
    end
end
rng(16);
for k = 1:100
    p = rand(12,2).*[10 2+8*rand]; hullIdx = convhull(p); v = p(hullIdx,:);
    shapes(end+1) = struct('name',sprintf('random convex %d',k),'family',"random convex",'vertices',fcn_INTERNAL_ccw(v)); %#ok<AGROW>
end
k = 0;
while k<100
    n = randi([6 14]); a = sort(rand(n,1))*2*pi;
    if max(diff([a; a(1)+2*pi]))>pi*0.9 || min(diff([a; a(1)+2*pi]))<0.12, continue, end
    stretch = 1 + 3*rand;   % elongated, so a major axis exists
    v = (2+8*rand(n,1)).*[stretch*cos(a) sin(a)];
    rot = rand*pi; v = v*[cos(rot) sin(rot); -sin(rot) cos(rot)];
    k = k+1;
    shapes(end+1) = struct('name',sprintf('random star %d',k),'family',"random star",'vertices',fcn_INTERNAL_ccw([v; v(1,:)])); %#ok<AGROW>
end
% The drawn shapes turned through 6 angles: the answer should not depend
% on how the shape is turned
for k = 1:numel(drawn)
    for rot = [17 40 75 110 145 170]*pi/180
        v = drawn(k).vertices*[cos(rot) sin(rot); -sin(rot) cos(rot)];
        shapes(end+1) = struct('name',sprintf('%s turned %.0f deg',drawn(k).name,rot*180/pi),'family',"drawn, turned",'vertices',v); %#ok<AGROW>
    end
end

% ---------- each shape ----------
N = numel(shapes);
res = struct('name',{shapes.name},'family',{shapes.family});
for k = 1:N
    v = shapes(k).vertices;
    if ~isequal(v(1,:),v(end,:)), v = [v; v(1,:)]; end %#ok<AGROW>
    res(k).Ncorners = size(v,1)-1;
    try
        res(k).simple = fcn_INTERNAL_isSimple(v);
        [res(k).rectAngle, res(k).aspect, res(k).rect] = fcn_INTERNAL_minAreaRect(v(1:end-1,:));
        [res(k).pcaAngle, res(k).pcaElongation] = fcn_INTERNAL_pcaAxis(v);
    catch
        % A shape with no area (all corners on a line): no bounding box
        res(k).simple = false; res(k).rectAngle = NaN; res(k).aspect = NaN; res(k).rect = [];
        res(k).pcaAngle = NaN; res(k).pcaElongation = NaN;
    end
    try
        [~, cuts, skel] = evalc('fcn_VSkel_polytopeFindVertexSkeleton(v, -1)');
        [res(k).edgeAngle, res(k).edge, res(k).edgeDepth, res(k).Ndepths, res(k).maxPieces] = fcn_INTERNAL_lastEdge(skel, cuts);
        [res(k).segAngle, ~, ~] = fcn_INTERNAL_lastSegment(skel);
        res(k).finalCut = cuts(end);
        res(k).error = '';
    catch ME
        res(k).edgeAngle = NaN; res(k).segAngle = NaN; res(k).edge = []; res(k).edgeDepth = NaN; res(k).Ndepths = NaN; res(k).maxPieces = NaN; res(k).finalCut = NaN;
        res(k).error = ME.message;
    end
    res(k).errRect = fcn_INTERNAL_angleDiff(res(k).edgeAngle, res(k).rectAngle);
    res(k).errPca  = fcn_INTERNAL_angleDiff(res(k).edgeAngle, res(k).pcaAngle);
    res(k).rectVsPca = fcn_INTERNAL_angleDiff(res(k).rectAngle, res(k).pcaAngle);
    res(k).segErrRect = fcn_INTERNAL_angleDiff(res(k).segAngle, res(k).rectAngle);
end
fprintf(fid,'Definition A (latest line-segment piece anywhere): %d of %d shapes have one; median error against the rectangle %.1f deg\n', ...
    sum(~isnan([res.segAngle])), N, median([res(~isnan([res.segAngle])).segErrRect]));
fprintf(fid,'Definition B (last stretch of the longest-surviving piece), used below.\n');

% ---------- summary ----------
families = unique([res.family],'stable');
fprintf(fid,'\nPer family: shapes, with a last edge, median / 90th percentile / max angle error (deg) against the min-area rectangle and against the area''s principal axis\n');
for f = families
    m = [res.family]==f; hasEdge = m & ~isnan([res.edgeAngle]);
    eR = [res(hasEdge).errRect]; eP = [res(hasEdge).errPca];
    fprintf(fid,'%-16s %4d shapes, %4d with a last edge | rect: %5.1f %5.1f %5.1f | pca: %5.1f %5.1f %5.1f\n', f, sum(m), sum(hasEdge), ...
        median(eR), prctile(eR,90), max(eR), median(eP), prctile(eP,90), max(eP));
end
% By elongation: does it hold better for long shapes?
fprintf(fid,'\nBy aspect ratio of the min-area rectangle (all families with a last edge):\n');
hasEdge = ~isnan([res.edgeAngle]);
bins = [1 1.2 1.5 2 3 100];
for b = 1:numel(bins)-1
    m = hasEdge & [res.aspect]>=bins(b) & [res.aspect]<bins(b+1);
    fprintf(fid,'aspect %4.1f-%5.1f: %4d shapes | median error rect %5.1f, pca %5.1f | within 10 deg of rect: %3.0f%%, of pca: %3.0f%% | rect vs pca median %5.1f\n', ...
        bins(b), bins(b+1), sum(m), median([res(m).errRect]), median([res(m).errPca]), 100*mean([res(m).errRect]<=10), 100*mean([res(m).errPca]<=10), median([res(m).rectVsPca]));
end
fprintf(fid,'\nShapes whose skeleton leaves no line segment (ends at a point): %d of %d\n', sum(~hasEdge & cellfun(@isempty,{res.error})), N);
fprintf(fid,'Shapes whose skeleton failed: %d\n', sum(~cellfun(@isempty,{res.error})));
fprintf(fid,'\nEach drawn and test shape (name, corners, simple, aspect, pca elongation, pieces max, last edge depth/of, errors rect/pca, rect vs pca):\n');
for k = find(ismember([res.family],["drawn","test shape","drawn, turned"]))
    fprintf(fid,'%-38s %4d %d %5.2f %5.2f %2d %3d/%3d | %5.1f %5.1f | %5.1f %s\n', res(k).name, res(k).Ncorners, res(k).simple, res(k).aspect, res(k).pcaElongation, ...
        res(k).maxPieces, res(k).edgeDepth, res(k).Ndepths, res(k).errRect, res(k).errPca, res(k).rectVsPca, res(k).error);
end
save(fullfile(scratch,'obbW045.mat'),'res','shapes');

% ---------- figures (6 x 4 in, 300 dpi, for the results file) ----------
% Figure 1: the drawn shapes with the last edge, the min-area rectangle
% and the principal axis
fh = figure('Visible','off','Units','inches','Position',[1 1 6 4],'Name','Claude: W045 gallery');
tl = tiledlayout(fh,2,3,'TileSpacing','compact','Padding','compact');
galleryNames = {'pedestrian','horse','tree','cyclist','dog','showcase floor plan'};
for g = 1:numel(galleryNames)
    k = find(strcmp({res.name},galleryNames{g}),1);
    ah = nexttile(tl); hold(ah,'on'); axis(ah,'equal'); axis(ah,'off');
    v = shapes(k).vertices;
    fill(ah, v(:,1), v(:,2), [0.85 0.85 0.85], 'EdgeColor',[0.3 0.3 0.3]);
    r = res(k).rect;
    plot(ah, r([1:end 1],1), r([1:end 1],2), '--', 'Color',[0 0.45 0.74], 'LineWidth',1);
    c = mean(v(1:end-1,:),1); L = 0.5*max(range(v));
    u = [cosd(res(k).pcaAngle) sind(res(k).pcaAngle)];
    plot(ah, c(1)+[-1 1]*L*u(1), c(2)+[-1 1]*L*u(2), ':', 'Color',[0.47 0.67 0.19], 'LineWidth',1.5);
    if ~isempty(res(k).edge)
        e = res(k).edge;
        plot(ah, e(:,1), e(:,2), '-', 'Color',[0.85 0.1 0.1], 'LineWidth',3);
    end
    title(ah, sprintf('%s: %.0f° / %.0f°', galleryNames{g}, res(k).errRect, res(k).errPca), 'FontSize',7, 'Interpreter','none');
end
title(tl, 'Last skeleton edge (red), min-area rectangle (blue dashed), principal axis (green dotted)', 'FontSize',8);
exportgraphics(fh, fullfile(imageFolder,'VSkel_research_lastEdge_gallery.png'), 'Resolution',300);
close(fh);

% Figure 2: angle error against elongation
fh = figure('Visible','off','Units','inches','Position',[1 1 6 4],'Name','Claude: W045 errors');
ah = axes(fh); hold(ah,'on'); grid(ah,'on');
colours = lines(numel(families));
for f = 1:numel(families)
    m = [res.family]==families(f) & hasEdge;
    scatter(ah, [res(m).aspect], [res(m).errRect], 14, colours(f,:), 'filled', 'MarkerFaceAlpha',0.6, 'DisplayName',families(f));
end
set(ah,'XScale','log'); xlim(ah,[1 12]); ylim(ah,[0 90]);
xlabel(ah,'Aspect ratio of the min-area bounding rectangle (long / short)');
ylabel(ah,'Angle between last edge and rectangle''s long side (deg)');
legend(ah,'Location','northeast','FontSize',7);
title(ah,'Does the last skeleton edge give the major axis?','FontSize',9);
exportgraphics(fh, fullfile(imageFolder,'VSkel_research_lastEdge_error.png'), 'Resolution',300);
close(fh);
fprintf(fid,'%s done\n',char(datetime('now','Format','yyyy-MM-dd HH:mm')));
end

%% Functions follow
function v = fcn_INTERNAL_ccw(v)
% Closed, counter-clockwise
if ~isequal(v(1,:),v(end,:)), v = [v; v(1,:)]; end
x = v(1:end-1,1); y = v(1:end-1,2);
if sum(x.*circshift(y,-1)-circshift(x,-1).*y)<0, v = flipud(v); end
end

function flag = fcn_INTERNAL_isSimple(v)
% True if the closed loop does not cross itself (polyshape needs no repair)
lastwarn('','');
ps = polyshape(v(1:end-1,:));
[~, id] = lastwarn;
flag = isempty(id) && ps.NumRegions==1 && ps.NumHoles==0;
end

function [majorAngle, aspect, rect] = fcn_INTERNAL_minAreaRect(p)
% Minimum-area bounding rectangle: one side lies on a hull edge, so try
% each hull edge's direction. majorAngle (deg, 0-180) is the long side.
hullIdx = convhull(p); h = p(hullIdx,:);
best = inf;
for i = 1:size(h,1)-1
    a = atan2(h(i+1,2)-h(i,2), h(i+1,1)-h(i,1));
    R = [cos(a) -sin(a); sin(a) cos(a)];
    q = h*R;                    % coordinates along and across the edge
    w = range(q(:,1)); t = range(q(:,2));
    if w*t < best
        best = w*t;
        lo = min(q); hi = max(q);
        corners = [lo(1) lo(2); hi(1) lo(2); hi(1) hi(2); lo(1) hi(2)];
        rect = corners*R';
        if w>=t, majorAngle = a; aspect = w/t; else, majorAngle = a+pi/2; aspect = t/w; end
    end
end
majorAngle = mod(majorAngle*180/pi,180);
end

function [majorAngle, elongation] = fcn_INTERNAL_pcaAxis(v)
% Principal axis of the area (second moments of the polygon)
x = v(:,1); y = v(:,2);
x0 = x(1:end-1); x1 = x(2:end); y0 = y(1:end-1); y1 = y(2:end);
cr = x0.*y1 - x1.*y0;
A = sum(cr)/2;
cx = sum((x0+x1).*cr)/(6*A); cy = sum((y0+y1).*cr)/(6*A);
Sxx = sum((x0.^2 + x0.*x1 + x1.^2).*cr)/12 - A*cx^2;    % integral of x^2
Syy = sum((y0.^2 + y0.*y1 + y1.^2).*cr)/12 - A*cy^2;
Sxy = sum((x0.*y1 + 2*x0.*y0 + 2*x1.*y1 + x1.*y0).*cr)/24 - A*cx*cy;
[V, D] = eig([Sxx Sxy; Sxy Syy]);
[lam, order] = sort(diag(D),'descend');
u = V(:,order(1));
majorAngle = mod(atan2(u(2),u(1))*180/pi,180);
elongation = sqrt(lam(1)/max(lam(2),eps));
end

function [angleDeg, edge, depth, Ndepths, maxPieces] = fcn_INTERNAL_lastEdge(skel, cuts)
% The last skeleton edge (definition B, used for the results): in the
% piece that survives longest (it collapses at the final cut), the last
% stretch of the skeleton. If that piece is a line segment, the segment;
% otherwise the longest of its corners' paths into the final point (for a
% long thin shape: the spine). Definition A (the latest line-segment piece
% anywhere) is fcn_INTERNAL_lastSegment.
angleDeg = NaN; edge = []; depth = NaN;
Ndepths = numel(skel);
maxPieces = max(arrayfun(@(s) numel(s.polytope), skel));
if Ndepths<2, return, end
d = Ndepths-1;
dt = cuts(end) - cuts(d);
bestSize = -1;
for p = 1:numel(skel(d).polytope)
    P = skel(d).polytope(p);
    endPoints = P.Vertices + P.vector_direction_of_unit_cut*dt;
    spread = max(vecnorm(endPoints - mean(endPoints,1),2,2));
    pieceSize = max(range(P.Vertices,1));
    if spread <= 1e-6*max(pieceSize,1e-12) + 1e-9 && pieceSize>bestSize
        bestSize = pieceSize;
        finalPoint = mean(endPoints,1);
        if size(P.Vertices,1)==2
            edge = P.Vertices;
        else
            [~, far] = max(vecnorm(P.Vertices - finalPoint,2,2));
            edge = [P.Vertices(far,:); finalPoint];
        end
    end
end
if ~isempty(edge) && norm(diff(edge))>0
    depth = d;
    angleDeg = mod(atan2(edge(2,2)-edge(1,2), edge(2,1)-edge(1,1))*180/pi,180);
else
    edge = [];
end
end

function [angleDeg, edge, depth] = fcn_INTERNAL_lastSegment(skel)
% Definition A: the latest depth holding a two-vertex piece; the longest
% such piece if there are several
angleDeg = NaN; edge = []; depth = NaN;
Ndepths = numel(skel);
for d = Ndepths:-1:1
    best = 0;
    for p = 1:numel(skel(d).polytope)
        P = skel(d).polytope(p);
        if size(P.Vertices,1)==2
            L = norm(diff(P.Vertices));
            if L>best
                best = L; edge = P.Vertices;
            end
        end
    end
    if best>0
        depth = d;
        angleDeg = mod(atan2(edge(2,2)-edge(1,2), edge(2,1)-edge(1,1))*180/pi,180);
        return
    end
end
end

function d = fcn_INTERNAL_angleDiff(a, b)
% Difference between two axis directions (deg), 0 to 90
d = mod(a-b,180); d = min(d,180-d);
end
