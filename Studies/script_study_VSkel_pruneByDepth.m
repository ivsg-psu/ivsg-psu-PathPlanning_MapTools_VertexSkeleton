% script_study_VSkel_pruneByDepth.m
% A research study (drafted with Claude, 2026-12-17; card #1 plan step 4,
% D067, D068): how close a shape grown back from a skeleton pruned by
% depth comes to the original. For each shape, the skeleton is pruned by
% N = 0, 1, 2, ... depths (fcn_VSkel_shapeAtExpansion's PruneDepths) and
% grown from its seed by its final cut, the size of the original. The
% pruned shape (the union of its pieces) is compared with the original:
% area missing, area extra, and the number of corners.
% Not on the path. Run from MATLAB with run('<repo>/Studies/script_study_VSkel_pruneByDepth.m').
% Writes pruneByDepth.txt in the temporary folder VSkel_Studies, and two
% figures into the repo's Images/ folder for
% Documents/Documentation_VertexSkeleton_research_pruneByDepth.md.
studyRun_main();
function studyRun_main()
repoRoot = fileparts(fileparts(mfilename('fullpath'))); % this file is in <repo>/Studies
outputFolder = fullfile(tempdir,'VSkel_Studies');
if ~isfolder(outputFolder), mkdir(outputFolder); end
imageFolder = fullfile(repoRoot,'Images');
cd(repoRoot);
evalc('evalin(''base'',''run(''''script_demo_VSkel.m'''')'')');
fid = fopen(fullfile(outputFolder,'pruneByDepth.txt'),'w','n','UTF-8');
cleanupObj = onCleanup(@() fclose('all')); %#ok<NASGU>
warningState = warning('off','all');
restoreWarnings = onCleanup(@() warning(warningState)); %#ok<NASGU>
fprintf(fid,'%s\n',char(datetime('now','Format','yyyy-MM-dd HH:mm')));

% ---------- EDIT HERE: shapes and levels ----------
shapeNames = {'square, one corner cut','showcase floor plan','single bush','drawn horse','drawn tree','drawn pedestrian','drawn dog','drawn cyclist'};
maxLevels = 6;
% ---------- end of EDIT HERE ----------

results = struct([]);
for ith_shape = 1:numel(shapeNames)
    loops = fcn_VSkel_loadTestShape(shapeNames{ith_shape});
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
    storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
    finalCut = cut_distance(end);
    original = fcn_INTERNAL_union(storedSkeleton.Base{1});
    depthsWithArea = find(~cellfun(@isempty, storedSkeleton.Base));
    maxN = min(maxLevels, max(depthsWithArea) - 1);
    for pruneDepths = 0:maxN
        [outlinePoints, thisCut, flagStopped] = fcn_VSkel_shapeAtExpansion(storedSkeleton, finalCut, PruneDepths=pruneDepths, FigNum=-1);
        pruned = fcn_INTERNAL_union(outlinePoints);
        r = struct();
        r.shape = shapeNames{ith_shape};
        r.level = pruneDepths;
        r.depthStartCut = cut_distance(pruneDepths+1);
        r.finalCut = finalCut;
        r.missing = area(subtract(original, pruned))/area(original);
        r.extra = area(subtract(pruned, original))/area(original);
        r.corners = sum(~isnan(outlinePoints(:,1))) - sum(isnan(outlinePoints(:,1)));  % each loop's repeated first point taken off
        r.originalCorners = sum(~isnan(storedSkeleton.Base{1}(:,1))) - sum(isnan(storedSkeleton.Base{1}(:,1)));
        r.pieces = sum(isnan(outlinePoints(:,1)));
        r.stopped = flagStopped;
        r.drawnCut = thisCut;
        r.pruned = pruned;
        r.original = original;
        results = [results r]; %#ok<AGROW>
        fprintf(fid,'%-24s N=%d  depth N+1 starts at cut %.3f of %.3f | corners %3d of %3d, loops %d | missing %6.2f%%  extra %6.2f%% | stopped %d (drawn at cut %.3f)\n', ...
            r.shape, r.level, r.depthStartCut, r.finalCut, r.corners, r.originalCorners, r.pieces, 100*r.missing, 100*r.extra, r.stopped, r.drawnCut);
    end
end
save(fullfile(outputFolder,'pruneByDepth.mat'),'results');

% Figure 1: four shapes, levels 0 to 3
galleryShapes = {'drawn horse','drawn tree','drawn cyclist','showcase floor plan'};
fh = figure('Visible','off','Units','inches','Position',[1 1 6 5.2],'Name','Claude: prune by depth gallery');
tl = tiledlayout(fh, numel(galleryShapes), 4, 'TileSpacing','tight','Padding','compact');
for ith_shape = 1:numel(galleryShapes)
    for pruneDepths = 0:3
        ah = nexttile(tl); hold(ah,'on'); axis(ah,'equal'); axis(ah,'off');
        k = find(strcmp({results.shape}, galleryShapes{ith_shape}) & [results.level]==pruneDepths);
        if isempty(k)
            title(ah, sprintf('%s, N=%d: none', galleryShapes{ith_shape}, pruneDepths), 'FontSize',6, 'Interpreter','none');
            continue
        end
        plot(ah, results(k).pruned, 'FaceColor',[0 0.45 0.74], 'FaceAlpha',0.4, 'EdgeColor',[0 0.25 0.6], 'LineWidth',0.5);
        plot(ah, results(k).original, 'FaceColor','none', 'EdgeColor','k', 'LineWidth',0.5);
        shortName = strrep(strrep(galleryShapes{ith_shape},'drawn ',''),'showcase ','');
        title(ah, sprintf('%s, N=%d: %d corners, %.1f%% off', shortName, pruneDepths, ...
            results(k).corners, 100*(results(k).missing + results(k).extra)), 'FontSize',6, 'Interpreter','none');
    end
end
title(tl, 'Original (black) and the shape grown back from a skeleton pruned by N depths (blue)', 'FontSize',8);
exportgraphics(fh, fullfile(imageFolder,'VSkel_research_pruneByDepth_gallery.png'), 'Resolution',300);
close(fh);

% Figure 2: area off (missing + extra) against level, every shape
fh = figure('Visible','off','Units','inches','Position',[1 1 6 4],'Name','Claude: prune by depth error');
ah = axes(fh); hold(ah,'on'); grid(ah,'on');
colours = lines(numel(shapeNames));
for ith_shape = 1:numel(shapeNames)
    k = find(strcmp({results.shape}, shapeNames{ith_shape}));
    plot(ah, [results(k).level], 100*([results(k).missing] + [results(k).extra]), '-o', 'Color', colours(ith_shape,:), ...
        'MarkerSize', 4, 'DisplayName', shapeNames{ith_shape});
end
xlabel(ah, 'Depths pruned, N'); ylabel(ah, 'Area off, missing + extra (% of the original)');
legend(ah, 'Location','northwest', 'FontSize',7, 'Interpreter','none');
title(ah, 'Grown back to full size from a skeleton pruned by depth', 'FontSize',9);
exportgraphics(fh, fullfile(imageFolder,'VSkel_research_pruneByDepth_error.png'), 'Resolution',300);
close(fh);
fprintf(fid,'%s done\n',char(datetime('now','Format','yyyy-MM-dd HH:mm')));
end

function shape = fcn_INTERNAL_union(outlinePoints)
% The shape an outline encloses: its counter-clockwise loops joined, its
% clockwise loops (holes) taken away. Pieces of a pruned shape may
% overlap; the union counts the overlap once.
shape = polyshape();
holes = polyshape();
loopBreaks = [0; find(isnan(outlinePoints(:,1))); size(outlinePoints,1)+1];
for ith_loop = 1:numel(loopBreaks)-1
    thisLoop = outlinePoints(loopBreaks(ith_loop)+1:loopBreaks(ith_loop+1)-1, :);
    if size(thisLoop,1) < 4
        continue
    end
    signedArea = 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
    if signedArea > 0
        shape = union(shape, polyshape(thisLoop(1:end-1,:)));
    elseif signedArea < 0
        holes = union(holes, polyshape(flipud(thisLoop(1:end-1,:))));
    end
end
shape = subtract(shape, holes);
end
