% script_study_VSkel_localityW048.m
% A research study of 2026-12-16 (drafted with Claude), moved into the repo
% on 2026-12-17 (Q172 A, D069) so it can be rerun: see Studies/README.md.
% Not on the path. Run from MATLAB with run('<repo>/Studies/script_study_VSkel_localityW048.m').
studyRun_main();
function studyRun_main()
% W048 (drafted with Claude, 2026-12-16): when an outline is edited in
% one place, which parts of the skeleton change, and can the region be
% predicted from the skeleton BEFORE the edit?
% Each wall's face (the region its moving front sweeps) comes from the
% weighted skeleton with all weights 1, whose faces carry wallIndex (it
% equals the library's skeleton, its TEST case 20001). Faces that share a
% boundary are neighbours. The predicted regions:
%    ring 0 = the faces of the edited walls (before the edit),
%    ring 1 = ring 0 plus their neighbours, ring 2 = plus theirs.
% The changed skeleton: points sampled along the skeleton before and
% after the edit that are not on the other skeleton (tolerance 1e-6 of
% the shape's size). For each changed point: the smallest ring holding it.
% Writes localityW048.txt and figures into the repo's Images/.
scratch  = fullfile(tempdir,'VSkel_Studies'); % results (.txt, .mat) go here
if ~isfolder(scratch), mkdir(scratch); end
repoRoot = fileparts(fileparts(mfilename('fullpath'))); % this file is in <repo>/Studies
imageFolder = fullfile(repoRoot,'Images');
cd(repoRoot);
evalc('evalin(''base'',''run(''''script_demo_VSkel.m'''')'')');
addpath(fileparts(mfilename('fullpath'))); % the study helpers in Studies/
fid = fopen(fullfile(scratch,'localityW048.txt'),'w','n','UTF-8');
cleanupObj = onCleanup(@() fclose('all')); %#ok<NASGU>
fprintf(fid,'%s\n',char(datetime('now','Format','yyyy-MM-dd HH:mm')));
warningState = warning('off','all');
restoreWarnings = onCleanup(@() warning(warningState)); %#ok<NASGU>
rng(48);

drawn = fcn_VSkel_studyDrawnShapes();
bush = fcn_VSkel_loadTestShape('single bush');
shapeList = struct('name',{drawn.name, 'single bush'}, 'v',[{drawn.vertices}, bush(1)]);
% Removal edits: corners to delete (found by coordinates), per shape
removals = {
    'tree',       [0.55 3.90; 0.50 4.00],                         'twig removed';
    'pedestrian', [0.30 0.95; 0.34 0.92; 0.36 0.97; 0.22 1.12],   'front arm removed';
    'horse',      [0.15 1.10; 0.05 0.70; 0.12 0.70; 0.22 1.00],   'tail removed';
    'dog',        [1.02 0.75; 0.98 0.78],                         'tail removed'};

edits = struct('shape',{},'label',{},'before',{},'after',{},'editedBefore',{});
for s = 1:numel(shapeList)
    v = fcn_INTERNAL_open(shapeList(s).v);
    sizeShape = max(range(v,1));
    % 4 nudges: one corner moved by 1% of the size, random direction
    for k = 1:4
        i = randi(size(v,1)); a = 2*pi*rand;
        w = v; w(i,:) = w(i,:) + 0.01*sizeShape*[cos(a) sin(a)];
        if ~fcn_INTERNAL_simple(w), continue, end
        edits(end+1) = struct('shape',shapeList(s).name,'label',sprintf('corner %d nudged 1%%',i), ...
            'before',v,'after',w,'editedBefore',[mod(i-2,size(v,1))+1 i]); %#ok<AGROW>
    end
    r = find(strcmp(removals(:,1), shapeList(s).name));
    if ~isempty(r)
        gone = false(size(v,1),1);
        for q = 1:size(removals{r,2},1)
            gone = gone | vecnorm(v - removals{r,2}(q,:),2,2) < 1e-9;
        end
        idx = find(gone);
        % edited walls before: every wall touching a removed corner
        walls = unique([idx; mod(idx-2,size(v,1))+1]);
        edits(end+1) = struct('shape',shapeList(s).name,'label',removals{r,3}, ...
            'before',v,'after',v(~gone,:),'editedBefore',walls'); %#ok<AGROW>
    end
end

res = struct([]);
for e = 1:numel(edits)
    B = edits(e).before; A = edits(e).after;
    sizeShape = max(range(B,1)); tol = 1e-6*sizeShape;
    [facesB, ~] = fcn_INTERNAL_faces(B);
    segB = fcn_INTERNAL_skeletonSegments(B);
    segA = fcn_INTERNAL_skeletonSegments(A);
    ptsB = fcn_INTERNAL_sample(segB, sizeShape/400);
    ptsA = fcn_INTERNAL_sample(segA, sizeShape/400);
    changed = [ptsB(fcn_INTERNAL_distToSegs(ptsB, segA) > tol,:); ptsA(fcn_INTERNAL_distToSegs(ptsA, segB) > tol,:)];
    % rings from the faces before the edit
    adj = fcn_INTERNAL_adjacency(facesB, 1e-6*sizeShape);
    ring = inf(numel(facesB),1); ring(edits(e).editedBefore) = 0;
    for k = 1:6
        for w = find(ring==k-1)'
            nb = find(adj(w,:)); ring(nb(ring(nb)>k)) = k;
        end
    end
    region = cell(1,4);
    for k = 0:3
        region{k+1} = union(facesB(ring<=k));
    end
    ringOfPoint = inf(size(changed,1),1);
    for k = 3:-1:0
        inR = isinterior(polybuffer(region{k+1}, 1e-4*sizeShape), changed(:,1), changed(:,2));
        ringOfPoint(inR) = k;
    end
    A0 = area(polyshape(B));
    % changed points in no ring: are they outside the old outline (the
    % moved corner's own new ground)?
    outsideRings = isinf(ringOfPoint);
    outsideOld = ~isinterior(polybuffer(polyshape(B), 1e-4*sizeShape), changed(:,1), changed(:,2));
    if any(outsideRings)
        fprintf(fid,'      %d changed points in no ring; %d of them outside the old outline\n', sum(outsideRings), sum(outsideRings & outsideOld));
    end
    rr = struct('shape',edits(e).shape,'label',edits(e).label,'Nchanged',size(changed,1), ...
        'share0',mean(ringOfPoint<=0),'share1',mean(ringOfPoint<=1),'share2',mean(ringOfPoint<=2), ...
        'maxRing',max([ringOfPoint; -inf]),'area0',area(region{1})/A0,'area1',area(region{2})/A0,'area2',area(region{3})/A0, ...
        'changedLengthShare', size(changed,1)/max(size(ptsB,1)+size(ptsA,1),1));
    res = [res rr]; %#ok<AGROW>
    fprintf(fid,'%-12s %-22s changed pts %5d (%4.1f%% of skeleton) | inside ring 0: %5.1f%%, ring 1: %5.1f%%, ring 2: %5.1f%%, worst ring %s | ring areas %4.1f%% %4.1f%% %4.1f%% of the shape\n', ...
        rr.shape, rr.label, rr.Nchanged, 100*rr.changedLengthShare, 100*rr.share0, 100*rr.share1, 100*rr.share2, num2str(rr.maxRing), 100*rr.area0, 100*rr.area1, 100*rr.area2);
    edits(e).changed = changed; edits(e).region = region; edits(e).segA = segA; edits(e).segB = segB;
end
fprintf(fid,'\nAll edits: changed points inside ring 0 %.1f%%, ring 1 %.1f%%, ring 2 %.1f%% (point-weighted); edits fully inside ring 1: %d of %d, ring 2: %d of %d\n', ...
    100*sum([res.share0].*[res.Nchanged])/sum([res.Nchanged]), 100*sum([res.share1].*[res.Nchanged])/sum([res.Nchanged]), ...
    100*sum([res.share2].*[res.Nchanged])/sum([res.Nchanged]), sum([res.maxRing]<=1), numel(res), sum([res.maxRing]<=2), numel(res));
save(fullfile(scratch,'localityW048.mat'),'res');

% Figure: four edits, the rings and the changed skeleton
pick = [find(strcmp({edits.label},'twig removed'),1), find(strcmp({edits.label},'front arm removed'),1), ...
        find(strcmp({edits.label},'tail removed') & strcmp({edits.shape},'horse'),1), find(strcmp({edits.shape},'single bush'),1)];
fh = figure('Visible','off','Units','inches','Position',[1 1 6 4.4],'Name','Claude: W048 locality');
tl = tiledlayout(fh,2,2,'TileSpacing','compact','Padding','compact');
for g = pick
    ah = nexttile(tl); hold(ah,'on'); axis(ah,'equal'); axis(ah,'off');
    plot(ah, edits(g).region{3}, 'FaceColor',[1 0.9 0.6], 'FaceAlpha',0.6, 'EdgeColor','none');
    plot(ah, edits(g).region{2}, 'FaceColor',[1 0.75 0.4], 'FaceAlpha',0.6, 'EdgeColor','none');
    plot(ah, edits(g).region{1}, 'FaceColor',[0.95 0.45 0.2], 'FaceAlpha',0.6, 'EdgeColor','none');
    S = edits(g).segB; plot(ah, S(:,[1 3])', S(:,[2 4])', '-', 'Color',[0.55 0.55 0.55], 'LineWidth',0.3);
    B = edits(g).before; plot(ah, B([1:end 1],1), B([1:end 1],2), 'k-', 'LineWidth',0.5);
    A = edits(g).after;  plot(ah, A([1:end 1],1), A([1:end 1],2), 'b--', 'LineWidth',0.5);
    C = edits(g).changed; plot(ah, C(:,1), C(:,2), '.', 'Color',[0.8 0 0], 'MarkerSize',3);
    k = find(strcmp({res.shape},edits(g).shape) & strcmp({res.label},edits(g).label),1);
    title(ah, sprintf('%s, %s: %.0f%% in ring 1', edits(g).shape, edits(g).label, 100*res(k).share1), 'FontSize',7, 'Interpreter','none');
end
title(tl,'Edited walls'' faces (dark), +neighbours (ring 1), +theirs (ring 2); changed skeleton (red)','FontSize',8);
exportgraphics(fh, fullfile(imageFolder,'VSkel_research_locality.png'), 'Resolution',300);
close(fh);
fprintf(fid,'%s done\n',char(datetime('now','Format','yyyy-MM-dd HH:mm')));
end

%% Functions follow
function v = fcn_INTERNAL_open(v)
if isequal(v(1,:),v(end,:)), v = v(1:end-1,:); end
x = v(:,1); y = v(:,2);
if sum(x.*circshift(y,-1)-circshift(x,-1).*y)<0, v = flipud(v); end
end

function flag = fcn_INTERNAL_simple(v)
lastwarn('',''); ps = polyshape(v); [~, id] = lastwarn;
flag = isempty(id) && ps.NumRegions==1 && ps.NumHoles==0;
end

function [faces, cuts] = fcn_INTERNAL_faces(v)
% Each wall's face, from the weighted skeleton with weights 1 (wallIndex)
[~, cuts, skel] = evalc('fcn_VSkel_polytopeFindWeightedSkeleton([v; v(1,:)], Weights=ones(size(v,1),1), FigNum=-1)');
Nw = size(v,1);
quads = cell(Nw,1);
for d = 1:numel(skel)-1
    dt = cuts(d+1) - cuts(d);
    for p = 1:numel(skel(d).polytope)
        P = skel(d).polytope(p);
        if isempty(P.Faces) || size(P.Vertices,1)<2, continue, end
        moved = P.Vertices + P.vector_direction_of_unit_cut*dt;
        for f = 1:size(P.Faces,1)
            a = P.Faces(f,1); b = P.Faces(f,2); w = P.wallIndex(f);
            q = [P.Vertices(a,:); P.Vertices(b,:); moved(b,:); moved(a,:)];
            if polyarea(q(:,1),q(:,2)) > 0
                quads{w}{end+1} = polyshape(q, 'Simplify', true); %#ok<AGROW>
            end
        end
    end
end
faces = repmat(polyshape(), Nw, 1);
for w = 1:Nw
    if ~isempty(quads{w}), faces(w) = union([quads{w}{:}]); end
end
end

function adj = fcn_INTERNAL_adjacency(faces, tol)
% Faces that share a boundary (touch after a small grow)
N = numel(faces); adj = false(N);
grown = arrayfun(@(f) polybuffer(f, tol), faces);
for i = 1:N
    for j = i+1:N
        if area(faces(j))>0 && area(grown(i))>0 && overlaps(grown(i), faces(j))
            if area(intersect(grown(i), faces(j))) > tol^2
                adj(i,j) = true; adj(j,i) = true;
            end
        end
    end
end
end

function seg = fcn_INTERNAL_skeletonSegments(v)
[~, cuts, skel] = evalc('fcn_VSkel_polytopeFindVertexSkeleton([v; v(1,:)], -1)');
[nodes, edges] = fcn_VSkel_pruneVertexSkeleton(cuts, skel, Levels=0, FigNum=-1);
seg = [nodes(edges(:,1),:) nodes(edges(:,2),:)];
end

function pts = fcn_INTERNAL_sample(seg, step)
pts = zeros(0,2);
for i = 1:size(seg,1)
    a = seg(i,1:2); b = seg(i,3:4); n = max(2, ceil(norm(b-a)/step));
    t = linspace(0,1,n)'; pts = [pts; a + t*(b-a)]; %#ok<AGROW>
end
end

function d = fcn_INTERNAL_distToSegs(pts, seg)
d = inf(size(pts,1),1);
for i = 1:size(seg,1)
    a = seg(i,1:2); ab = seg(i,3:4) - a;
    t = max(0,min(1,((pts-a)*ab')/max(ab*ab',eps)));
    d = min(d, vecnorm(pts - (a + t*ab),2,2));
end
end
