% script_study_VSkel_potentialFieldsW057.m
% A research study of 2026-12-26 (drafted with Claude, card W057): does the
% vertex skeleton help a potential field that gets stuck? See
% Documents/Documentation_VertexSkeleton_research_potentialFields.md,
% section 5 for the plan (written before any run) and section 6 for the
% results.
% Not on the path. Run from MATLAB with run('<repo>/Studies/script_study_VSkel_potentialFieldsW057.m').
%
% The environment variable VSKEL_STUDY_PART chooses what runs:
%    'all' (default)  the study, then the figures (about 4 min with
%                     6 threads, perhaps 10 min without)
%    'quick'          the same steps on very few pairs, to test the code
%    'figures'        the figures and the demo's data only, from the saved
%                     results
%    'demoData'       the demo's data only, from the saved results
% Results: <temporary folder>/VSkel_Studies/potentialFieldsW057.txt and .mat;
% figures: Images/VSkel_study_potentialFields_*.png; what menu demo 11
% (script_demo_VSkel_potentialFields) shows: Data/demoData_VSkel_potentialFields.mat
studyRun_main();

function studyRun_main()
% Runs the parts asked for
scratch  = fullfile(tempdir,'VSkel_Studies'); % results (.txt, .mat) go here
if ~isfolder(scratch), mkdir(scratch); end
repoRoot = fileparts(fileparts(mfilename('fullpath'))); % this file is in <repo>/Studies
part = getenv('VSKEL_STUDY_PART');
if isempty(part), part = 'all'; end
flagRunStudy = ~any(strcmp(part,{'figures','demoData'}));
if flagRunStudy % the figures need only the saved results, not the library
    cd(repoRoot);
    evalc('evalin(''base'',''run(''''script_demo_VSkel.m'''')'')');
end
warningState = warning('off','all');
restoreWarnings = onCleanup(@() warning(warningState));

resultsName = 'potentialFieldsW057';
if strcmp(part,'quick'), resultsName = 'potentialFieldsW057_quick'; end
resultsFile = fullfile(scratch,[resultsName '.mat']);

if flagRunStudy
    fid = fopen(fullfile(scratch,[resultsName '.txt']),'w','n','UTF-8');
    closeFile = onCleanup(@() fclose(fid));
    results = fcn_INTERNAL_study(fid, strcmp(part,'quick'));
    save(resultsFile,'results','-v7.3');
    clear closeFile
end
if ~strcmp(part,'quick')
    loaded = load(resultsFile,'results');
    if ~strcmp(part,'demoData')
        fcn_INTERNAL_figures(loaded.results, fullfile(repoRoot,'Images'));
    end
    fcn_INTERNAL_saveDemoData(loaded.results, fullfile(repoRoot,'Data','demoData_VSkel_potentialFields.mat'));
end
end

%% fcn_INTERNAL_saveDemoData
function fcn_INTERNAL_saveDemoData(results, demoFile)
% What menu demo 11 shows, in one small file: the shares, the stalls, and
% one pair's paths on the U rack map (the pair of the example figure)
demoData.Source = 'Studies/script_study_VSkel_potentialFieldsW057.m (seed 2, 200 pairs per map)';
demoData.RobotRadius = results.radius;
demoData.MethodNames = {results.tuning.name};
[K, M] = deal(numel(results.tuning), numel(results.maps));
field = [results.runs{:,1}]; hard = ~[field.reached]; escape = [results.runs{:,4}];
demoData.Npairs = numel(field);
demoData.Nstalls = sum(hard);
for k = 1:K
    R = [results.runs{:,k}]; ok = [R.reached];
    demoData.ReachedPercent(k,1) = 100*mean(ok);
    demoData.StallsFreed(k,1) = sum(ok & hard);
    both = hard & ok & [escape.reached];
    demoData.LengthAgainstEscape(k,1) = median([R(both).length]./[escape(both).length]);
    demoData.SmallestClearance(k,1) = median([R(ok).minClearance]);
    for m = 1:M, demoData.ReachedPercentByMap(k,m) = 100*mean([results.runs{m,k}.reached]); end
end
for m = 1:M
    G = results.maps(m).graphs;
    R = results.runs{m,1};
    demoData.Maps(m) = struct('Name',results.maps(m).name,'Loops',{results.maps(m).loops},'Stalls',vertcat(R([R.reason]==2).firstStall), ...
        'Npairs',numel(R),'HallwayNodes',G(1).nodes,'HallwayEdges',G(1).edges,'VoronoiNodes',single(G(2).nodes),'VoronoiEdges',uint16(G(2).edges));
end
i = fcn_INTERNAL_examplePair(results);
demoData.Example.Start = results.pairs{4}(i,1:2);
demoData.Example.Goal = results.pairs{4}(i,3:4);
wanted = [1 3 4 7]; fieldNames = {'Field','RandomEscape','HallwayEscape','HallwayOnly'};
for j = 1:numel(wanted)
    demoData.Example.(fieldNames{j}) = results.runs{4,wanted(j)}(i).path;
end
save(demoFile,'demoData');
fprintf(1,'Demo data saved: %s\n', demoFile);
end % Ends fcn_INTERNAL_saveDemoData

%% fcn_INTERNAL_examplePair
function i = fcn_INTERNAL_examplePair(results)
% The first pair on the U rack map whose plain field stalls inside the rack
% (or, if there is none, the first that stalls)
R = results.runs{4,1}; stalls = vertcat(R.firstStall);
inRack = find(stalls(:,1)>9 & stalls(:,1)<12.2 & stalls(:,2)>3.9 & stalls(:,2)<8.2 & [results.runs{4,4}.reached]');
if isempty(inRack), inRack = find([R.reason]==2); end
i = inRack(1);
end % Ends fcn_INTERNAL_examplePair

%% fcn_INTERNAL_study
function results = fcn_INTERNAL_study(fid, flag_quick)
% The whole study: checks, controls, tuning, comparison, sensitivity

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% EDIT HERE: the settings of the study
radius       = 0.2;    % robot radius, m
stepLength   = 0.05;   % robot step, m
Ntune        = 50;     % tuning pairs per map (seed 1)
Ncompare     = 200;    % comparison pairs per map (seed 2)
Nvary        = 100;    % pairs per map when the radius, step or seed varies
Ncontrol     = 50;     % pairs per control
voronoiSpacing = 0.05; % spacing of wall points for the Voronoi graph, m
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if flag_quick, Ntune = 3; Ncompare = 6; Nvary = 3; Ncontrol = 5; end
base = struct('radius',radius,'step',stepLength);
startTime = tic;

% --- The maps -----------------------------------------------------------
mapNames = {'showcase warehouse','warehouse with perimeter pillars','showcase floor plan with loop','U rack'};
for m = 1:numel(mapNames)
    maps(m) = fcn_INTERNAL_makeMap(mapNames{m}, voronoiSpacing); %#ok<AGROW>
end
fcn_INTERNAL_say(fid,'== Maps (radius %.2f m) ==\n', radius);
for m = 1:numel(maps)
    for g = 1:2
        H = fcn_INTERNAL_usable(maps(m).graphs(g), radius);
        fcn_INTERNAL_say(fid,'%-34s %-9s edges %5d, usable %5d, connected parts %d\n', maps(m).name, H.name, size(H.edges,1), sum(H.use), H.Nparts);
    end
end

% --- Check 1 and 3: distances -------------------------------------------
fcn_INTERNAL_say(fid,'\n== Check 1: distance function against wall points 1 mm apart ==\n');
stream = RandStream('mt19937ar','Seed',11);
for m = 1:numel(maps)
    P = fcn_INTERNAL_randomFree(maps(m), 0, 300, stream);
    exact = fcn_INTERNAL_clearance(maps(m), P);
    sampled = fcn_INTERNAL_sampledDistance(maps(m), P);
    inPoly = isinterior(maps(m).poly, P);
    fcn_INTERNAL_say(fid,'%-34s largest difference %.2e m; inside agrees with polyshape at %d of %d points\n', maps(m).name, max(abs(exact-sampled)), sum(inPoly), size(P,1));
end
fcn_INTERNAL_say(fid,'\n== Check 3: clearance at the ends of a skeleton edge against the whole edge ==\n');
for m = 1:numel(maps)
    G = maps(m).graphs(1);
    endsOnly = min(G.endClearances,[],2);
    ownEnds = min(reshape(fcn_INTERNAL_clearance(maps(m), G.nodes(G.edges(:),:)),[],2),[],2);
    shortfall = ownEnds - G.edgeClearance;
    [worst, iw] = max(shortfall);
    sampledEnds = min(reshape(fcn_INTERNAL_sampledDistance(maps(m), G.nodes(G.edges(:),:)),[],2),[],2);
    fcn_INTERNAL_say(fid,'%-34s true distance at the ends minus library clearances: %.4f to %.4f m (over 1 mm on %d of %d edges); true distance against wall points: at most %.1e m\n', ...
        maps(m).name, min(ownEnds-endsOnly), max(ownEnds-endsOnly), sum(ownEnds-endsOnly>1e-3), numel(endsOnly), max(abs(ownEnds-sampledEnds)));
    fcn_INTERNAL_say(fid,'%-34s ends minus whole edge: max %.4f m (edge from (%.3f, %.3f) to (%.3f, %.3f), ends %.4f, whole %.4f), over 1 mm on %d edges | cut minus true distance at ends: max %.3f m\n', ...
        '', worst, G.nodes(G.edges(iw,1),:), G.nodes(G.edges(iw,2),:), ownEnds(iw), G.edgeClearance(iw), sum(shortfall>1e-3), G.maxCutExcess);
    for r = [0.1 0.2 0.3 0.4 0.6 0.8 1.0]
        differ = (endsOnly>=r) ~= (G.edgeClearance>=r);
        if any(differ), fcn_INTERNAL_say(fid,'%-34s robot radius %.1f m: library clearances and the whole edge disagree on whether %d edges are usable\n', '', r, sum(differ)); end
    end
end

% --- Tuning (seed 1) ----------------------------------------------------
fieldGrid  = fcn_INTERNAL_grid([0.001 0.01 0.1 1],[0.3 0.6 1.2]);  % repulsion strength, range (m)
shapedGrid = fcn_INTERNAL_grid([0.3 1 3 10],[0.6 1.2 2.4]);
% method, graph (1 skeleton, 2 Voronoi), 12-setting table, own setting: default, then the 4 tried
methods = { ...
    'Field',                    'field',  1, fieldGrid,  NaN, NaN; ...
    'Shaped field',             'shaped', 1, shapedGrid, 0.3, [0.1 0.3 1 3]; ...   % how fast the repulsion falls, m
    'Random escape',            'random', 1, fieldGrid,  3,   [1 3 6 12]; ...      % length of the random walk, m
    'Hallway escape',           'escape', 1, fieldGrid,  0.5, [0 0.5 2 Inf]; ...   % how much lower the potential must be to leave the hallway
    'Hallway escape, Voronoi',  'escape', 2, fieldGrid,  0.5, [0 0.5 2 Inf]; ...
    'Hallway first',            'first',  1, fieldGrid,  1,   [0.5 1 2 4]; ...     % how far ahead the pull is, m
    'Hallway only',             'only',   1, [NaN NaN],  0,   [0 1]; ...           % 1: leave the route when the goal is in sight
    'Hallway only, Voronoi',    'only',   2, [NaN NaN],  0,   [0 1]};
for m = 1:numel(maps)
    tunePairs{m} = fcn_INTERNAL_pairs(maps(m), radius, Ntune, 1); %#ok<AGROW>
end
fcn_INTERNAL_say(fid,'\n== Tuning: %d pairs per map, seed 1 ==\n', Ntune);
for k = 1:size(methods,1)
    grid12 = methods{k,4};
    reach = nan(size(grid12,1),1); ratio = reach;
    for s = 1:size(grid12,1)
        S = struct('kr',grid12(s,1),'rho0',grid12(s,2),'own',methods{k,5});
        [reach(s), ratio(s)] = fcn_INTERNAL_score(maps, tunePairs, methods{k,2}, methods{k,3}, S, base);
        fcn_INTERNAL_say(fid,'%-26s strength %6.3f range %4.1f own %5.2f: reached %5.1f%%, median length ratio %.3f\n', methods{k,1}, S.kr, S.rho0, S.own, 100*reach(s), ratio(s));
    end
    best = fcn_INTERNAL_pick(reach, ratio);
    chosen = struct('kr',grid12(best,1),'rho0',grid12(best,2),'own',methods{k,5});
    ownValues = methods{k,6}; ownReach = nan(size(ownValues)); ownRatio = ownReach;
    if ~isnan(ownValues(1))
        for s = 1:numel(ownValues)
            S = chosen; S.own = ownValues(s);
            [ownReach(s), ownRatio(s)] = fcn_INTERNAL_score(maps, tunePairs, methods{k,2}, methods{k,3}, S, base);
            fcn_INTERNAL_say(fid,'%-26s    own setting %5.2f: reached %5.1f%%, median length ratio %.3f\n', methods{k,1}, S.own, 100*ownReach(s), ownRatio(s));
        end
        chosen.own = ownValues(fcn_INTERNAL_pick(ownReach, ownRatio));
    end
    fcn_INTERNAL_say(fid,'%-26s CHOSEN strength %.3f range %.1f own %.2f   (%.0f s so far)\n', methods{k,1}, chosen.kr, chosen.rho0, chosen.own, toc(startTime));
    tuning(k) = struct('name',methods{k,1},'kind',methods{k,2},'graph',methods{k,3},'grid',grid12,'reach',reach,'ratio',ratio, ...
        'ownValues',ownValues,'ownReach',ownReach,'ownRatio',ownRatio,'chosen',chosen); %#ok<AGROW>
end

% --- Controls -----------------------------------------------------------
fcn_INTERNAL_say(fid,'\n== Controls (%d pairs each) ==\n', Ncontrol);
rooms = fcn_INTERNAL_makeMap('separate rooms', voronoiSpacing);
stream = RandStream('mt19937ar','Seed',5);
inBox = @(box,n) [box(1)+(box(2)-box(1))*rand(stream,n,1), box(3)+(box(4)-box(3))*rand(stream,n,1)];
controls = { ...
    'Separate rooms (all must fail)',        rooms,   [inBox([0.5 5.5 0.5 3.5],Ncontrol) inBox([7.5 12.5 0.5 3.5],Ncontrol)]; ...
    'Deep in the U rack (field must fail)',  maps(4), [inBox([9 11.5 4.5 7.5],Ncontrol)  inBox([15 19 4.5 7.5],Ncontrol)]; ...
    'Open floor (field must succeed)',       maps(4), [inBox([1 6 1 11],Ncontrol)        inBox([1 6 1 11],Ncontrol)]};
for c = 1:size(controls,1)
    fcn_INTERNAL_say(fid,'%s\n', controls{c,1});
    for k = 1:numel(tuning)
        R = fcn_INTERNAL_runAll(controls{c,2}, controls{c,3}, tuning(k), base);
        controlReached(c,k) = sum([R.reached]); %#ok<AGROW>
        fcn_INTERNAL_say(fid,'    %-26s reached %3d of %d\n', tuning(k).name, controlReached(c,k), Ncontrol);
    end
end

% --- Comparison (seed 2) ------------------------------------------------
fcn_INTERNAL_say(fid,'\n== Comparison: %d pairs per map, seed 2 ==\n', Ncompare);
for m = 1:numel(maps)
    pairs{m} = fcn_INTERNAL_pairs(maps(m), radius, Ncompare, 2); %#ok<AGROW>
    wide = polybuffer(maps(m).poly, -radius, 'JointType','round');
    sameRegion = fcn_INTERNAL_sameRegion(wide, pairs{m});
    hidden{m} = false(Ncompare,1); %#ok<AGROW>
    for i = 1:Ncompare
        hidden{m}(i) = fcn_INTERNAL_segmentClearance(maps(m), pairs{m}(i,1:2), pairs{m}(i,3:4)) < radius;
        bound{m}(i,1) = fcn_INTERNAL_shortestBound(maps(m), pairs{m}(i,1:2), pairs{m}(i,3:4)); %#ok<AGROW>
    end
    fcn_INTERNAL_say(fid,'%-34s pairs joined by wide enough space %d of %d; goal hidden from the start in %d\n', maps(m).name, sum(sameRegion), Ncompare, sum(hidden{m}));
    for k = 1:numel(tuning)
        runs{m,k} = fcn_INTERNAL_runAll(maps(m), pairs{m}, tuning(k), base); %#ok<AGROW>
    end
    fcn_INTERNAL_say(fid,'    (%.0f s so far)\n', toc(startTime));
end
fcn_INTERNAL_report(fid, maps, tuning, runs, pairs, bound, hidden, radius);

% --- Hallway only without its own setting (added after the first results)
fcn_INTERNAL_say(fid,'\n== Added after the first results: how much of Hallway only is the short cut when the goal is in sight ==\n');
plain = tuning(7); plain.chosen.own = 0;
escapeAll = [runs{:,4}]; fieldAll = [runs{:,1}]; plainAll = [];
for m = 1:numel(maps), plainAll = [plainAll fcn_INTERNAL_runAll(maps(m), pairs{m}, plain, base)]; end %#ok<AGROW>
hard = ~[fieldAll.reached];
q = [plainAll.length]./[escapeAll.length];
fcn_INTERNAL_say(fid,'without the short cut: reached %.1f%%, length ratio median %.3f, smallest clearance median %.3f m\n', 100*mean([plainAll.reached]), median([plainAll.ratio]), median([plainAll.minClearance]));
fcn_INTERNAL_say(fid,'length / Hallway escape: median %.3f on all pairs, %.3f on the %d pairs where the plain field failed\n', median(q), median(q(hard)), sum(hard));

% --- Every stall: is there a way out? -----------------------------------
fcn_INTERNAL_say(fid,'\n== Every first stall of the plain field: the way out ==\n');
for m = 1:numel(maps)
    H = fcn_INTERNAL_usable(maps(m).graphs(1), radius);
    R = runs{m,1}; stalled = find([R.reason]==2);
    straightAway = nan(numel(stalled),1); uphillGap = straightAway;
    for j = 1:numel(stalled)
        p = R(stalled(j)).firstStall;
        [~, q] = fcn_INTERNAL_connect(maps(m), H, p, radius);
        if ~isempty(q), straightAway(j) = norm(q-p); end
        uphillGap(j) = fcn_INTERNAL_uphill(maps(m), H, p, stepLength);
    end
    fcn_INTERNAL_say(fid,'%-34s stalls %3d | straight way to a hallway: %3d, median %.2f m, longest %.2f m | uphill in clearance passes within 0.05 m of a hallway: %3d, within 0.15 m: %3d, largest gap %.2f m\n', ...
        maps(m).name, numel(stalled), sum(~isnan(straightAway)), median(straightAway,'omitnan'), max([straightAway;0]), sum(uphillGap<=0.05), sum(uphillGap<=0.15), max([uphillGap;0]));
end

% --- Does the result hold when the setting of the study changes? --------
% 'more room': strength 0.1, range 0.6 m for every field (strength 1 and
% range 1.2 for the shaped field). Added after the code test, before the
% comparison: tuning by length alone picks almost no repulsion.
variations = {'radius 0.1',0.1,stepLength,2; 'radius 0.3',0.3,stepLength,2; 'radius 0.4',0.4,stepLength,2; 'half the step',radius,stepLength/2,2; 'another seed',radius,stepLength,3; 'more room',radius,stepLength,2};
fcn_INTERNAL_say(fid,'\n== Variations: %d pairs per map, settings as tuned at radius %.1f ==\n', Nvary, radius);
for v = 1:size(variations,1)
    opts = struct('radius',variations{v,2},'step',variations{v,3});
    for k = 1:numel(tuning)
        method = tuning(k); pooled = [];
        if strcmp(variations{v,1},'more room')
            if strcmp(method.kind,'shaped'), method.chosen.kr = 1; method.chosen.rho0 = 1.2; else, method.chosen.kr = 0.1; method.chosen.rho0 = 0.6; end
        end
        for m = 1:numel(maps)
            thesePairs = fcn_INTERNAL_pairs(maps(m), opts.radius, Nvary, variations{v,4});
            R = fcn_INTERNAL_runAll(maps(m), thesePairs, method, opts);
            varyReach(v,k,m) = mean([R.reached]); pooled = [pooled R]; %#ok<AGROW>
        end
        ok = [pooled.reached];
        fcn_INTERNAL_say(fid,'%-14s %-26s reached %5.1f%%  (by map:%s) | length ratio %.3f | smallest clearance %.3f m, mean %.3f m (medians)\n', variations{v,1}, tuning(k).name, 100*mean(varyReach(v,k,:)), sprintf(' %5.1f', 100*varyReach(v,k,:)), ...
            median([pooled(ok).ratio]), median([pooled(ok).minClearance]), median([pooled(ok).meanClearance]));
    end
    fcn_INTERNAL_say(fid,'    (%.0f s so far)\n', toc(startTime));
end

% --- The weighted part --------------------------------------------------
weighted = fcn_INTERNAL_weighted(fid, radius, Nvary);

results = struct('maps',maps,'tuning',tuning,'pairs',{pairs},'hidden',{hidden},'bound',{bound},'runs',{runs}, ...
    'controls',{controls(:,1)},'controlReached',controlReached,'Ncontrol',Ncontrol,'variations',{variations(:,1)},'varyReach',varyReach, ...
    'weighted',weighted,'radius',radius);
fcn_INTERNAL_say(fid,'\nTotal time %.0f s\n', toc(startTime));
end % Ends fcn_INTERNAL_study

%% fcn_INTERNAL_say
function fcn_INTERNAL_say(fid, varargin)
% Prints one line to the results file and to the screen
fprintf(fid, varargin{:});
fprintf(1, varargin{:});
end % Ends fcn_INTERNAL_say

%% fcn_INTERNAL_grid
function settings = fcn_INTERNAL_grid(strengths, ranges)
% Every pair of a strength and a range, one per row
[a, b] = ndgrid(strengths, ranges);
settings = [a(:) b(:)];
end % Ends fcn_INTERNAL_grid

%% fcn_INTERNAL_pick
function best = fcn_INTERNAL_pick(reach, ratio)
% The plan's rule: most goals reached; within 0.5 points, shortest paths
candidates = find(reach >= max(reach) - 0.005);
[~, j] = min(ratio(candidates));
best = candidates(j);
end % Ends fcn_INTERNAL_pick

%% fcn_INTERNAL_makeMap
function map = fcn_INTERNAL_makeMap(name, voronoiSpacing)
% A map: its walls, and its two graphs (skeleton hallways and Voronoi)
if strcmp(name,'U rack')
    rack = [8 3.1; 13 3.1; 13 9; 8 9; 8 8.2; 12.2 8.2; 12.2 3.9; 8 3.9; 8 3.1]; % counter-clockwise
    loops = {[0 0; 20 0; 20 12; 0 12; 0 0], flipud(rack)};
elseif strcmp(name,'separate rooms')
    % Not square, so that each room keeps a hallway after pruning
    room = [0 0; 6 0; 6 4; 0 4; 0 0];
    loops = {room, room + [7 0]};
else
    loops = fcn_VSkel_loadTestShape(name);
end
map = fcn_INTERNAL_mapFromLoops(name, loops);

% The skeleton's hallways: corner branches pruned, dead-end rooms kept
[cuts, skeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
[nodes, edges, kept, clearances] = fcn_VSkel_pruneVertexSkeleton(cuts, skeleton, Levels=1, FigNum=-1);
G = fcn_INTERNAL_graph(map, 'skeleton', nodes, edges(kept,1:2));
G.endClearances = clearances(kept,:);
trueEnds = reshape(fcn_INTERNAL_clearance(map, nodes(edges(kept,1:2),:)),[],2);
G.maxCutExcess = max(max(edges(kept,3:4) - trueEnds));
map.graphs = G;

[nodes, edges] = fcn_INTERNAL_voronoiGraph(map, voronoiSpacing);
G = fcn_INTERNAL_graph(map, 'Voronoi', nodes, edges);
G.endClearances = []; G.maxCutExcess = NaN;
map.graphs(2) = G;
end % Ends fcn_INTERNAL_makeMap

%% fcn_INTERNAL_mapFromLoops
function map = fcn_INTERNAL_mapFromLoops(name, loops)
% The walls as row vectors, ready for fast distances
A = zeros(0,2); B = A; loopOf = zeros(0,1);
poly = polyshape();
for i = 1:numel(loops)
    v = loops{i};
    A = [A; v(1:end-1,:)]; B = [B; v(2:end,:)]; loopOf = [loopOf; i*ones(size(v,1)-1,1)]; %#ok<AGROW>
    x = v(:,1); y = v(:,2);
    isHole = sum(x(1:end-1).*y(2:end) - x(2:end).*y(1:end-1)) < 0;
    if isHole, poly = subtract(poly, polyshape(v(1:end-1,:))); else, poly = union(poly, polyshape(v(1:end-1,:))); end
end
map.name = name; map.loops = loops; map.poly = poly; map.A = A; map.B = B; map.loopOf = loopOf;
map.ax = A(:,1)'; map.ay = A(:,2)'; map.by = B(:,2)';
map.ex = B(:,1)'-A(:,1)'; map.ey = B(:,2)'-A(:,2)';
map.len2 = map.ex.^2 + map.ey.^2;
map.slopeInverse = map.ex./map.ey; % Inf or NaN for level walls, never used there
map.cornerSees = [];
map.graphs = struct([]);
map.cornerSees = fcn_INTERNAL_cornerSees(map);
end % Ends fcn_INTERNAL_mapFromLoops

%% fcn_INTERNAL_clearance
function d = fcn_INTERNAL_clearance(map, P)
% True distance from each point to the nearest wall; negative outside
dx = P(:,1) - map.ax; dy = P(:,2) - map.ay;
t = min(max((dx.*map.ex + dy.*map.ey)./map.len2, 0), 1);
d = sqrt(min((dx - t.*map.ex).^2 + (dy - t.*map.ey).^2, [], 2));
crosses = ((map.ay > P(:,2)) ~= (map.by > P(:,2))) & (P(:,1) < map.ax + dy.*map.slopeInverse);
outside = mod(sum(crosses,2),2)==0;
d(outside) = -d(outside);
end % Ends fcn_INTERNAL_clearance

%% fcn_INTERNAL_sampledDistance
function d = fcn_INTERNAL_sampledDistance(map, P)
% The independent check: distance to wall points 1 mm apart, no projection
W = fcn_INTERNAL_wallPoints(map, 0.001);
d = inf(size(P,1),1);
for i = 1:size(P,1)
    d(i) = sqrt(min(sum((W - P(i,:)).^2,2)));
end
end % Ends fcn_INTERNAL_sampledDistance

%% fcn_INTERNAL_wallPoints
function [W, wallOf] = fcn_INTERNAL_wallPoints(map, spacing)
% Points along every wall, each wall's start included, its end not
W = cell(size(map.A,1),1); wallOf = W;
for i = 1:size(map.A,1)
    n = max(1, ceil(sqrt(map.len2(i))/spacing));
    t = (0:n-1)'/n;
    W{i} = map.A(i,:) + t.*(map.B(i,:)-map.A(i,:));
    wallOf{i} = i*ones(n,1);
end
W = vertcat(W{:}); wallOf = vertcat(wallOf{:});
end % Ends fcn_INTERNAL_wallPoints

%% fcn_INTERNAL_segmentClearance
function d = fcn_INTERNAL_segmentClearance(map, p, q)
% The smallest distance from the straight segment p-q to any wall (exact:
% two segments that do not cross are closest at an end of one of them);
% -1 if the segment crosses a wall or starts outside
ends = fcn_INTERNAL_clearance(map, [p; q]);
if any(ends<=0), d = -1; return, end
u = q - p;
side = @(X) u(1)*(X(:,2)-p(2)) - u(2)*(X(:,1)-p(1));
sideA = side(map.A); sideB = side(map.B);
sideP = map.ex'.*(p(2)-map.A(:,2)) - map.ey'.*(p(1)-map.A(:,1));
sideQ = map.ex'.*(q(2)-map.A(:,2)) - map.ey'.*(q(1)-map.A(:,1));
if any(sideA.*sideB<=0 & sideP.*sideQ<=0 & (abs(sideA)+abs(sideB))>0)
    d = -1; return
end
t = min(max(((map.A - p)*u')/max(u*u',realmin),0),1); % every corner is the start of one wall
d = min([ends; sqrt(sum((map.A - p - t*u).^2,2))]);
end % Ends fcn_INTERNAL_segmentClearance

%% fcn_INTERNAL_graph
function G = fcn_INTERNAL_graph(map, name, nodes, edges)
% A graph of hallways, with each edge's length and its smallest clearance
% along the whole edge
G.name = name; G.nodes = nodes; G.edges = edges;
G.lengths = vecnorm(nodes(edges(:,1),:) - nodes(edges(:,2),:),2,2);
G.edgeClearance = zeros(size(edges,1),1);
for e = 1:size(edges,1)
    G.edgeClearance(e) = fcn_INTERNAL_segmentClearance(map, nodes(edges(e,1),:), nodes(edges(e,2),:));
end
G.endClearances = []; G.maxCutExcess = NaN;
end % Ends fcn_INTERNAL_graph

%% fcn_INTERNAL_usable
function H = fcn_INTERNAL_usable(G, radius)
% The part of a graph the robot fits through
H = G;
H.use = G.edgeClearance >= radius;
H.edges = G.edges(H.use,:); H.lengths = G.lengths(H.use);
H.net = graph(H.edges(:,1), H.edges(:,2), H.lengths, size(G.nodes,1));
part = conncomp(H.net);
H.Nparts = numel(unique(part(H.edges(:,1))));
H.p1 = G.nodes(H.edges(:,1),:); H.u = G.nodes(H.edges(:,2),:) - H.p1;
H.edges = H.edges; H.len2 = sum(H.u.^2,2);
H.sx = H.p1(:,1)'; H.sy = H.p1(:,2)'; H.ux = H.u(:,1)'; H.uy = H.u(:,2)'; H.l2 = H.len2';
end % Ends fcn_INTERNAL_usable

%% fcn_INTERNAL_voronoiGraph
function [nodes, edges] = fcn_INTERNAL_voronoiGraph(map, spacing)
% The Voronoi graph of the walls, from points along them: the centres of
% neighbouring Delaunay triangles, joined where the two wall points
% between them lie on walls that are neither the same nor neighbours
% (those would be the corner branches, pruned from the skeleton as well)
[W, wallOf] = fcn_INTERNAL_wallPoints(map, spacing);
dt = delaunayTriangulation(W);
centres = circumcenter(dt);
E = dt.edges;
attached = edgeAttachments(dt, E);
Nwalls = size(map.A,1);
nextWall = zeros(Nwalls,1);
for i = 1:Nwalls
    sameLoop = find(map.loopOf==map.loopOf(i));
    nextWall(i) = sameLoop(mod(find(sameLoop==i), numel(sameLoop))+1);
end
keep = cellfun(@numel, attached)==2;
wa = wallOf(E(:,1)); wb = wallOf(E(:,2));
keep = keep & wa~=wb & nextWall(wa)~=wb & nextWall(wb)~=wa;
pairsOfTriangles = vertcat(attached{keep});
insideCentre = fcn_INTERNAL_clearance(map, centres) > 0;
pairsOfTriangles = pairsOfTriangles(all(insideCentre(pairsOfTriangles),2),:);
[nodes, ~, nodeOf] = uniquetol(centres, 1e-6, 'ByRows', true, 'DataScale', 1);
edges = unique(sort(nodeOf(pairsOfTriangles),2),'rows');
edges = edges(edges(:,1)~=edges(:,2),:);
end % Ends fcn_INTERNAL_voronoiGraph

%% fcn_INTERNAL_randomFree
function P = fcn_INTERNAL_randomFree(map, margin, n, stream)
% n random points at least margin from every wall
low = min(map.A); high = max(map.A);
P = zeros(0,2);
while size(P,1) < n
    X = low + rand(stream, 4*n, 2).*(high-low);
    P = [P; X(fcn_INTERNAL_clearance(map,X) > margin,:)]; %#ok<AGROW>
end
P = P(1:n,:);
end % Ends fcn_INTERNAL_randomFree

%% fcn_INTERNAL_pairs
function pairs = fcn_INTERNAL_pairs(map, radius, n, seed)
% n random start and goal pairs, at least 3 m apart, 0.1 m more than the
% robot's radius from every wall
stream = RandStream('mt19937ar','Seed',seed);
pairs = zeros(0,4);
while size(pairs,1) < n
    P = fcn_INTERNAL_randomFree(map, radius+0.1, 2*n, stream);
    X = [P(1:n,:) P(n+1:end,:)];
    pairs = [pairs; X(vecnorm(X(:,1:2)-X(:,3:4),2,2)>=3,:)]; %#ok<AGROW>
end
pairs = pairs(1:n,:);
end % Ends fcn_INTERNAL_pairs

%% fcn_INTERNAL_sameRegion
function same = fcn_INTERNAL_sameRegion(poly, pairs)
% Whether start and goal lie in one connected region of a polyshape
pieces = regions(poly);
same = false(size(pairs,1),1);
for i = 1:numel(pieces)
    same = same | (isinterior(pieces(i),pairs(:,1:2)) & isinterior(pieces(i),pairs(:,3:4)));
end
end % Ends fcn_INTERNAL_sameRegion

%% fcn_INTERNAL_sees
function flag = fcn_INTERNAL_sees(map, p, q)
% Whether a point robot can go straight from p to q, touching allowed
u = q - p;
sideA = u(1)*(map.A(:,2)-p(2)) - u(2)*(map.A(:,1)-p(1));
sideB = u(1)*(map.B(:,2)-p(2)) - u(2)*(map.B(:,1)-p(1));
sideP = map.ex'.*(p(2)-map.A(:,2)) - map.ey'.*(p(1)-map.A(:,1));
sideQ = map.ex'.*(q(2)-map.A(:,2)) - map.ey'.*(q(1)-map.A(:,1));
tol = 1e-9;
flag = ~any(((sideA>tol & sideB<-tol)|(sideA<-tol & sideB>tol)) & ((sideP>tol & sideQ<-tol)|(sideP<-tol & sideQ>tol)));
if flag
    t = (0.5:199.5)'/200;
    flag = all(fcn_INTERNAL_clearance(map, p + t.*u) > -1e-6);
end
end % Ends fcn_INTERNAL_sees

%% fcn_INTERNAL_cornerSees
function D = fcn_INTERNAL_cornerSees(map)
% Straight distances between the corners that see each other, Inf elsewhere
n = size(map.A,1);
D = inf(n);
for i = 1:n
    for j = i+1:n
        if fcn_INTERNAL_sees(map, map.A(i,:), map.A(j,:))
            D(i,j) = norm(map.A(i,:)-map.A(j,:)); D(j,i) = D(i,j);
        end
    end
end
end % Ends fcn_INTERNAL_cornerSees

%% fcn_INTERNAL_shortestBound
function L = fcn_INTERNAL_shortestBound(map, p, q)
% The shortest path of a point robot (visibility graph): no path of the
% disc robot can be shorter
if fcn_INTERNAL_sees(map, p, q), L = norm(p-q); return, end
n = size(map.A,1);
D = inf(n+2); D(1:n,1:n) = map.cornerSees;
for i = 1:n
    if fcn_INTERNAL_sees(map, p, map.A(i,:)), D(i,n+1) = norm(p-map.A(i,:)); D(n+1,i) = D(i,n+1); end
    if fcn_INTERNAL_sees(map, q, map.A(i,:)), D(i,n+2) = norm(q-map.A(i,:)); D(n+2,i) = D(i,n+2); end
end
[a, b] = find(triu(isfinite(D),1));
net = graph(a, b, D(sub2ind(size(D),a,b)), n+2);
L = distances(net, n+1, n+2);
end % Ends fcn_INTERNAL_shortestBound

%% fcn_INTERNAL_potential
function U = fcn_INTERNAL_potential(map, H, P, pull, goal, kind, S, radius)
% The potential at each point. pull is where the attraction points (the
% goal, or a point moving along a route). Infinite where the robot would
% touch a wall.
d = fcn_INTERNAL_clearance(map, P);
rho = d - radius;
toGoal = sqrt((P(:,1)-goal(1)).^2 + (P(:,2)-goal(2)).^2);
toPull = sqrt((P(:,1)-pull(1)).^2 + (P(:,2)-pull(2)).^2);
near = rho < S.rho0;
push = zeros(size(rho));
if strcmp(kind,'shaped')
    toHall = fcn_INTERNAL_toHallway(H, P);
    push(near) = S.kr*(S.own./(S.own+rho(near))).*(toHall(near)./(d(near)+toHall(near))).*((rho(near)-S.rho0)/S.rho0).^2;
else
    push(near) = 0.5*S.kr*(1./rho(near) - 1/S.rho0).^2;
end
U = toPull + push.*min(1,toGoal).^2; % the push fades within 1 m of the goal
U(rho<=0) = Inf;
end % Ends fcn_INTERNAL_potential

%% fcn_INTERNAL_toHallway
function d = fcn_INTERNAL_toHallway(H, P)
% Distance from each point to the nearest hallway the robot fits through
if isempty(H.sx), d = 1e6*ones(size(P,1),1); return, end % no hallway at all
dx = P(:,1) - H.sx; dy = P(:,2) - H.sy;
t = min(max((dx.*H.ux + dy.*H.uy)./H.l2, 0), 1);
d = sqrt(min((dx - t.*H.ux).^2 + (dy - t.*H.uy).^2, [], 2));
end % Ends fcn_INTERNAL_toHallway

%% fcn_INTERNAL_stepDown
function [p, U, moved] = fcn_INTERNAL_stepDown(map, H, p, U, pull, goal, kind, S, opts)
% One step to the lowest of 64 points on a circle of one step, or of
% 0.01 m if none is lower. moved is false at a stall.
persistent circle
if isempty(circle)
    a = (0:63)'*2*pi/64; circle = [cos(a) sin(a)];
end
moved = false;
for h = [opts.step 0.01]
    X = p + h*circle;
    [low, i] = min(fcn_INTERNAL_potential(map, H, X, pull, goal, kind, S, opts.radius));
    if low < U - 1e-9
        p = X(i,:); U = low; moved = true;
        return
    end
end
end % Ends fcn_INTERNAL_stepDown

%% fcn_INTERNAL_descend
function [path, status] = fcn_INTERNAL_descend(map, H, p, goal, kind, S, opts, budget)
% Follows the field from p. status: 1 goal reached, 2 stall, 4 out of budget
maxSteps = ceil(budget/0.01);
path = zeros(min(maxSteps,20000)+2,2); n = 1; path(1,:) = p; travelled = 0;
U = fcn_INTERNAL_potential(map, H, p, goal, goal, kind, S, opts.radius);
status = 4;
while travelled < budget && n < size(path,1)-1
    if norm(p-goal) <= 0.1
        n = n+1; path(n,:) = goal; status = 1; break
    end
    [q, U, moved] = fcn_INTERNAL_stepDown(map, H, p, U, goal, goal, kind, S, opts);
    if ~moved, status = 2; break, end
    travelled = travelled + norm(q-p);
    p = q; n = n+1; path(n,:) = p;
end
path = path(1:n,:);
end % Ends fcn_INTERNAL_descend

%% fcn_INTERNAL_connect
function [edge, q] = fcn_INTERNAL_connect(map, H, p, radius)
% The nearest hallway point the robot can reach from p in a straight line
t = min(max(sum((p - H.p1).*H.u,2)./H.len2,0),1);
candidates = H.p1 + t.*H.u; edgeOf = (1:size(H.p1,1))';
for attempt = 1:2
    [~, order] = sort(sum((candidates-p).^2,2));
    for i = order'
        if fcn_INTERNAL_segmentClearance(map, p, candidates(i,:)) >= radius-1e-9
            edge = edgeOf(i); q = candidates(i,:); return
        end
    end
    % None of the nearest points of the edges: try points along each edge
    share = 0:0.1:1;
    candidates = reshape(permute(H.p1 + H.u.*reshape(share,1,1,[]),[1 3 2]),[],2);
    edgeOf = repmat((1:size(H.p1,1))', numel(share), 1);
end
edge = []; q = [];
end % Ends fcn_INTERNAL_connect

%% fcn_INTERNAL_route
function route = fcn_INTERNAL_route(map, H, p, goal, radius)
% Straight to the nearest hallway, along the graph, straight to the goal;
% empty if there is no such route
route = [];
[e1, q1] = fcn_INTERNAL_connect(map, H, p, radius);
[e2, q2] = fcn_INTERNAL_connect(map, H, goal, radius);
if isempty(q1) || isempty(q2), return, end
if e1==e2, route = [p; q1; q2; goal]; return, end
ends1 = H.edges(e1,:); ends2 = H.edges(e2,:);
D = distances(H.net, ends1, ends2) + vecnorm(H.nodes(ends1,:)-q1,2,2) + vecnorm(H.nodes(ends2,:)-q2,2,2)';
[shortest, i] = min(D(:));
if ~isfinite(shortest), return, end
[i1, i2] = ind2sub([2 2], i);
middle = shortestpath(H.net, ends1(i1), ends2(i2));
route = [p; q1; H.nodes(middle,:); q2; goal];
end % Ends fcn_INTERNAL_route

%% fcn_INTERNAL_dense
function dense = fcn_INTERNAL_dense(route, spacing)
% The same route with points at most spacing apart
route = double(route);
n = max(1, ceil(vecnorm(diff(route,1,1),2,2)/spacing)); % parts per straight piece
piece = repelem((1:numel(n))', n, 1);                   % the 1 keeps a column for one piece too
before = cumsum([0; n(1:end-1)]);                       % points before each piece
share = ((0:sum(n)-1)' - before(piece))./n(piece);
dense = [route(piece,:) + share.*(route(piece+1,:)-route(piece,:)); route(end,:)];
keep = [true; vecnorm(diff(dense,1,1),2,2)>1e-12];
dense = dense(keep,:);
end % Ends fcn_INTERNAL_dense

%% fcn_INTERNAL_runOne
function out = fcn_INTERNAL_runOne(map, H, method, p, goal, opts, bound, stream)
% One run. out.reason: 1 goal reached, 2 stall, 3 no way onto or along the
% hallway graph, 4 out of budget
S = method.chosen; kind = method.kind;
budget = 10*bound + 20; % metres; when the bound is Inf (separate rooms), 220
if ~isfinite(budget), budget = 220; end
out = struct('reached',false,'reason',2,'path',p,'Nstalls',0,'firstStall',[NaN NaN]);
switch kind
    case {'field','shaped','random','escape'}
        path = p; status = 2; travelled = 0;
        while true
            [piece, status] = fcn_INTERNAL_descend(map, H, path(end,:), goal, kind, S, opts, budget-travelled);
            path = [path; piece(2:end,:)]; %#ok<AGROW>
            travelled = sum(vecnorm(diff(path),2,2));
            if status~=2, break, end
            out.Nstalls = out.Nstalls + 1;
            if out.Nstalls==1, out.firstStall = path(end,:); end
            if any(strcmp(kind,{'field','shaped'})), break, end
            if strcmp(kind,'random')
                % Straight legs of 0.5 m in random directions, for own metres
                q = path(end,:); walked = 0; walk = zeros(0,2); tries = 0;
                while walked < S.own && tries < 1000
                    tries = tries+1;
                    a = 2*pi*rand(stream);
                    q2 = q + 0.5*[cos(a) sin(a)];
                    if fcn_INTERNAL_segmentClearance(map, q, q2) >= opts.radius
                        leg = fcn_INTERNAL_dense([q; q2], opts.step);
                        walk = [walk; leg(2:end,:)]; q = q2; walked = walked+0.5; %#ok<AGROW>
                    end
                end
                if isempty(walk), break, end
                path = [path; walk]; %#ok<AGROW>
            else
                % Along the hallway until the potential is lower than at the
                % stall by own, so that this stall cannot come back
                route = fcn_INTERNAL_route(map, H, path(end,:), goal, opts.radius);
                if isempty(route), status = 3; break, end
                route = fcn_INTERNAL_dense(route, opts.step);
                U = fcn_INTERNAL_potential(map, H, route, goal, goal, 'field', S, opts.radius);
                leave = find(U(2:end) < U(1) - max(S.own,1e-6), 1) + 1;
                if isempty(leave) || isinf(S.own)
                    path = [path; route(2:end,:)]; status = 1; %#ok<AGROW>
                    break
                end
                path = [path; route(2:leave,:)]; %#ok<AGROW>
            end
            travelled = sum(vecnorm(diff(path),2,2));
            if travelled >= budget, status = 4; break, end
        end
        out.path = path; out.reason = status;
    case 'first'
        route = fcn_INTERNAL_route(map, H, p, goal, opts.radius);
        if isempty(route), out.reason = 3; return, end
        route = fcn_INTERNAL_dense(route, 0.05);
        along = [0; cumsum(vecnorm(diff(route),2,2))];
        path = zeros(ceil(budget/opts.step)*2,2); path(1,:) = p; n = 1; at = 1; oldPull = NaN;
        out.reason = 4;
        while n < size(path,1)-1
            if norm(p-goal) <= 0.1
                n = n+1; path(n,:) = goal; out.reason = 1; break
            end
            window = find(along(at:end) <= along(at)+2*S.own) + at - 1;
            [~, i] = min(sum((route(window,:)-p).^2,2)); at = window(i);
            pullIndex = find(along >= along(at)+S.own, 1);
            if isempty(pullIndex), pullIndex = size(route,1); end
            pull = route(pullIndex,:);
            U = fcn_INTERNAL_potential(map, H, p, pull, goal, kind, S, opts.radius);
            [p, ~, moved] = fcn_INTERNAL_stepDown(map, H, p, U, pull, goal, kind, S, opts);
            if ~moved && pullIndex==oldPull
                out.reason = 2; out.Nstalls = 1; out.firstStall = p; break
            end
            oldPull = pullIndex;
            n = n+1; path(n,:) = p;
        end
        out.path = path(1:n,:);
    case 'only'
        route = fcn_INTERNAL_route(map, H, p, goal, opts.radius);
        if isempty(route), out.reason = 3; return, end
        route = fcn_INTERNAL_dense(route, opts.step);
        if S.own==1
            for i = 1:size(route,1)
                if fcn_INTERNAL_segmentClearance(map, route(i,:), goal) >= opts.radius
                    route = [route(1:i,:); fcn_INTERNAL_dense([route(i,:); goal], opts.step)]; break
                end
            end
        end
        out.path = route; out.reason = 1;
end
out.reached = out.reason==1;
end % Ends fcn_INTERNAL_runOne

%% fcn_INTERNAL_runAll
function R = fcn_INTERNAL_runAll(map, pairs, method, opts)
% One method on every pair, with each path's length and clearances
H = fcn_INTERNAL_usable(map.graphs(method.graph), opts.radius);
map = rmfield(map, {'poly','graphs'}); % not needed below
results = cell(1, size(pairs,1));
parfor (i = 1:size(pairs,1), fcn_INTERNAL_threads()) % the order does not matter: each pair has its own random stream
    bound = fcn_INTERNAL_shortestBound(map, pairs(i,1:2), pairs(i,3:4)); %#ok<PFBNS>

    stream = RandStream('mt19937ar','Seed',1000+i); % the same random walks whenever rerun
    out = fcn_INTERNAL_runOne(map, H, method, pairs(i,1:2), pairs(i,3:4), opts, bound, stream);
    dense = fcn_INTERNAL_dense([out.path; out.path(end,:)+1e-9], 0.025);
    d = fcn_INTERNAL_clearance(map, dense);
    out.length = sum(vecnorm(diff(out.path),2,2));
    out.ratio = out.length/bound;
    out.minClearance = min(d); out.meanClearance = mean(d);
    out.path = single(out.path);
    results{i} = out;
end
R = [results{:}];
end % Ends fcn_INTERNAL_runAll

%% fcn_INTERNAL_threads
function n = fcn_INTERNAL_threads()
% Up to 6 threads inside this one MATLAB, or 0 (an ordinary loop) where
% the Parallel Computing Toolbox is missing
persistent known
if isempty(known)
    known = 0;
    if license('test','Distrib_Computing_Toolbox') && ~isempty(which('parpool'))
        try
            pool = gcp('nocreate');
            if isempty(pool), pool = parpool('Threads', 6); end
            known = min(6, pool.NumWorkers);
        catch
            known = 0;
        end
    end
    fprintf(1,'Threads used: %d\n', known);
end
n = known;
end % Ends fcn_INTERNAL_threads

%% fcn_INTERNAL_score
function [reach, ratio] = fcn_INTERNAL_score(maps, pairs, kind, graphNumber, S, opts)
% Share of goals reached and median length ratio over all maps' pairs
method = struct('kind',kind,'graph',graphNumber,'chosen',S);
reached = []; ratios = [];
for m = 1:numel(maps)
    R = fcn_INTERNAL_runAll(maps(m), pairs{m}, method, opts);
    reached = [reached [R.reached]]; ratios = [ratios [R.ratio]]; %#ok<AGROW>
end
reach = mean(reached);
ratio = median(ratios(reached==1));
end % Ends fcn_INTERNAL_score

%% fcn_INTERNAL_uphill
function gap = fcn_INTERNAL_uphill(map, H, p, step)
% Climbs the true distance to the walls from p and returns how near the
% climb comes to a hallway
a = (0:63)'*2*pi/64; circle = [cos(a) sin(a)];
gap = fcn_INTERNAL_toHallway(H, p); d = fcn_INTERNAL_clearance(map, p);
for n = 1:2000
    moved = false;
    for h = [step 0.01]
        [high, i] = max(fcn_INTERNAL_clearance(map, p + h*circle));
        if high > d + 1e-9
            p = p + h*circle(i,:); d = high; moved = true; break
        end
    end
    gap = min(gap, fcn_INTERNAL_toHallway(H, p));
    if ~moved || gap <= 0.02, break, end
end
end % Ends fcn_INTERNAL_uphill

%% fcn_INTERNAL_report
function fcn_INTERNAL_report(fid, maps, tuning, runs, pairs, bound, hidden, radius)
% The tables of the comparison, and checks 1 and 2 on every path
K = numel(tuning); M = numel(maps);
fcn_INTERNAL_say(fid,'\nGoals reached, %% (by map, then all; then only pairs whose goal is hidden from the start)\n');
allHidden = vertcat(hidden{:})';
for k = 1:K
    perMap = zeros(1,M);
    for m = 1:M, perMap(m) = 100*mean([runs{m,k}.reached]); end
    R = [runs{:,k}]; ok = [R.reached]; n = numel(ok);
    [low, high] = fcn_INTERNAL_wilson(sum(ok), n);
    fcn_INTERNAL_say(fid,'%-26s%s | all %5.1f (95%% interval %.1f to %.1f) | hidden %5.1f of %d | stalls %d, no route %d, out of budget %d\n', tuning(k).name, sprintf(' %5.1f',perMap), ...
        100*mean(ok), 100*low, 100*high, 100*mean(ok(allHidden)), sum(allHidden), sum([R.reason]==2), sum([R.reason]==3), sum([R.reason]==4));
end
fcn_INTERNAL_say(fid,'\nReached paths: length / shortest possible (median, 90th percentile), smallest clearance (5th percentile, median, worst), mean clearance (median), stalls per run (mean)\n');
for k = 1:K
    R = [runs{:,k}]; ok = [R.reached]; q = [R(ok).ratio]; c = [R(ok).minClearance];
    fcn_INTERNAL_say(fid,'%-26s length %.3f, %.3f | smallest %.3f, %.3f, %.3f m | mean %.3f m | stalls %.2f\n', tuning(k).name, median(q), fcn_INTERNAL_share(q,0.9), ...
        fcn_INTERNAL_share(c,0.05), median(c), min(c), median([R(ok).meanClearance]), mean([R.Nstalls]));
end
fcn_INTERNAL_say(fid,'\nOnly the pairs where the plain field failed, and both methods reached: length of each method / length of Hallway escape\n');
field = [runs{:,1}]; escape = [runs{:,4}]; hard = ~[field.reached];
for k = 1:K
    R = [runs{:,k}]; both = hard & [R.reached] & [escape.reached];
    q = [R(both).length]./[escape(both).length];
    fcn_INTERNAL_say(fid,'%-26s reached %3d of %3d | median %.3f, middle half %.3f to %.3f | shorter than the escape on %d of %d\n', tuning(k).name, sum(hard & [R.reached]), sum(hard), ...
        median(q), fcn_INTERNAL_share(q,0.25), fcn_INTERNAL_share(q,0.75), sum(q<1-1e-3), numel(q));
end
fcn_INTERNAL_say(fid,'\nAll pairs both reached: length of each method / length of Hallway escape\n');
for k = 1:K
    R = [runs{:,k}]; both = [R.reached] & [escape.reached];
    q = [R(both).length]./[escape(both).length]; dc = [R(both).minClearance]-[escape(both).minClearance];
    fcn_INTERNAL_say(fid,'%-26s median %.3f, mean %.3f | shorter on %d, longer on %d of %d | smallest clearance minus escape''s: median %+.3f m\n', tuning(k).name, median(q), mean(q), sum(q<1-1e-3), sum(q>1+1e-3), numel(q), median(dc));
end
fcn_INTERNAL_say(fid,'\n== Checks 1 and 2 on every reached path ==\n');
for k = 1:K
    tooShort = 0; worstDifference = 0; worstClearance = Inf; Npaths = 0; gapToGoal = 0; longestStep = 0;
    for m = 1:M
        wallPoints = delaunayTriangulation(fcn_INTERNAL_wallPoints(maps(m), 0.01));
        R = runs{m,k};
        for i = find([R.reached])
            X = double(R(i).path); Npaths = Npaths+1;
            tooShort = tooShort + (R(i).length < bound{m}(i)*(1-1e-3) - 0.001);
            % nearest wall point to every path point, by MATLAB's own search
            [~, sampled] = nearestNeighbor(wallPoints, fcn_INTERNAL_dense([X; X(end,:)+1e-9],0.025));
            worstDifference = max(worstDifference, abs(min(sampled)-R(i).minClearance));
            worstClearance = min(worstClearance, min(sampled));
            longestStep = max(longestStep, max(vecnorm(diff(X),2,2)));
            gapToGoal = max([gapToGoal, norm(X(1,:)-pairs{m}(i,1:2)), norm(X(end,:)-pairs{m}(i,3:4))]);
        end
    end
    fcn_INTERNAL_say(fid,'%-26s paths %d | shorter than possible: %d | smallest clearance by wall points %.4f m (robot radius %.2f), differs from the exact one by at most %.4f m | longest step %.3f m | ends off the start or goal by at most %.1e m\n', ...
        tuning(k).name, Npaths, tooShort, worstClearance, radius, worstDifference, longestStep, gapToGoal);
end
end % Ends fcn_INTERNAL_report

%% fcn_INTERNAL_share
function value = fcn_INTERNAL_share(x, share)
% The value below which that share of x lies (no toolbox needed)
if isempty(x), value = NaN; return, end
x = sort(x(:)); value = x(max(1,ceil(share*numel(x))));
end % Ends fcn_INTERNAL_share

%% fcn_INTERNAL_wilson
function [low, high] = fcn_INTERNAL_wilson(successes, n)
% 95% interval of a share (Wilson)
z = 1.96; s = successes/n;
middle = (s + z^2/(2*n))/(1+z^2/n);
half = z*sqrt(s*(1-s)/n + z^2/(4*n^2))/(1+z^2/n);
low = max(0,middle-half); high = min(1,middle+half);
end % Ends fcn_INTERNAL_wilson

%% fcn_INTERNAL_weighted
function weighted = fcn_INTERNAL_weighted(fid, radius, Npairs)
% The hole-free floor plan, some walls twice as heavy: does the hallway
% route stay further from them?
loops = fcn_VSkel_loadTestShape('showcase floor plan');
v = loops{1}; map = fcn_INTERNAL_mapFromLoops('showcase floor plan', loops);
heavyWalls = [6 2.5 12 2.5; 12 0 15 0; 17 0 20 0; 20 0 20 8]; % the corridor's lower wall, the hall's lower walls and right wall
isHeavy = ismember([v(1:end-1,:) v(2:end,:)], heavyWalls, 'rows');
weights = ones(size(v,1)-1,1); weights(isHeavy) = 2;
heavyMap = map; heavyMap.A = map.A(isHeavy,:); heavyMap.B = map.B(isHeavy,:);
fcn_INTERNAL_say(fid,'\n== Weighted part: showcase floor plan (no holes), %d of %d walls with weight 2 ==\n', sum(isHeavy), numel(weights));
pairs = fcn_INTERNAL_pairs(map, radius, Npairs, 2);
for w = 1:2
    if w==1
        [cuts, skeleton, info] = fcn_VSkel_polytopeFindWeightedSkeleton(v, FigNum=-1);
    else
        [cuts, skeleton, info] = fcn_VSkel_polytopeFindWeightedSkeleton(v, Weights=weights, FigNum=-1);
    end
    [nodes, edges, kept, clearances] = fcn_VSkel_pruneVertexSkeleton(cuts, skeleton, Levels=1, FigNum=-1);
    G = fcn_INTERNAL_graph(map, 'skeleton', nodes, edges(kept,1:2));
    H = fcn_INTERNAL_usable(G, radius);
    trueEnds = reshape(fcn_INTERNAL_clearance(map, nodes(edges(kept,1:2),:)),[],2);
    fcn_INTERNAL_say(fid,'weights %d: zone %s, edges %d, usable %d, parts %d | library clearances minus true distance: %.3f to %.3f m\n', w, info.Zone, sum(kept), sum(H.use), H.Nparts, ...
        min(min(clearances(kept,:)-trueEnds)), max(max(clearances(kept,:)-trueEnds)));
    toHeavy = nan(Npairs,1); toAny = toHeavy; len = toHeavy; corridor = toHeavy;
    for i = 1:Npairs
        route = fcn_INTERNAL_route(map, H, pairs(i,1:2), pairs(i,3:4), radius);
        if isempty(route), continue, end
        X = fcn_INTERNAL_dense(route(2:end-1,:), 0.025); % the hallway part only
        dHeavy = inf(size(X,1),1);
        for j = find(isHeavy)'
            dHeavy = min(dHeavy, fcn_INTERNAL_toWall(map, j, X));
        end
        toHeavy(i) = min(dHeavy); toAny(i) = min(fcn_INTERNAL_clearance(map, X));
        inCorridor = X(:,1)>7 & X(:,1)<11 & X(:,2)>2.5 & X(:,2)<3.5;
        if any(inCorridor), corridor(i) = min(dHeavy(inCorridor)); end
        len(i) = sum(vecnorm(diff(route),2,2));
    end
    weighted(w) = struct('toHeavy',toHeavy,'toAny',toAny,'length',len,'corridor',corridor,'nodes',nodes,'edges',edges(kept,1:2),'loop',v,'isHeavy',isHeavy,'zone',info.Zone); %#ok<AGROW>
end
found = ~isnan(weighted(1).length) & ~isnan(weighted(2).length);
change = weighted(2).toHeavy(found) - weighted(1).toHeavy(found);
fcn_INTERNAL_say(fid,'routes found for both: %d of %d\n', sum(found), Npairs);
fcn_INTERNAL_say(fid,'smallest distance to a heavy wall: median %.3f to %.3f m; larger on %d, smaller on %d, the same (1 mm) on %d routes\n', median(weighted(1).toHeavy(found)), median(weighted(2).toHeavy(found)), sum(change>1e-3), sum(change<-1e-3), sum(abs(change)<=1e-3));
fcn_INTERNAL_say(fid,'in the 1 m corridor: distance to its heavy wall %.3f to %.3f m (%d routes)\n', median(weighted(1).corridor,'omitnan'), median(weighted(2).corridor,'omitnan'), sum(~isnan(weighted(2).corridor)));
fcn_INTERNAL_say(fid,'smallest distance to any wall: median %.3f to %.3f m; route length: median %.2f to %.2f m\n', median(weighted(1).toAny(found)), median(weighted(2).toAny(found)), median(weighted(1).length(found)), median(weighted(2).length(found)));
end % Ends fcn_INTERNAL_weighted

%% fcn_INTERNAL_toWall
function d = fcn_INTERNAL_toWall(map, j, X)
% Distance from each point to wall j
u = map.B(j,:)-map.A(j,:);
t = min(max(((X-map.A(j,:))*u')/(u*u'),0),1);
d = vecnorm(X-map.A(j,:)-t*u,2,2);
end % Ends fcn_INTERNAL_toWall

%% fcn_INTERNAL_figures
function fcn_INTERNAL_figures(results, imageFolder)
% The figures of the results section
blue = [37 125 224]/255; orange = [244 114 48]/255; aqua = [0 184 148]/255; violet = [106 76 226]/255;
ink = [25 25 25]/255; softInk = [102 102 102]/255; solid = [0.80 0.80 0.80];
K = numel(results.tuning); M = numel(results.maps); names = {results.tuning.name};

% 1. The maps, their hallways, and where the plain field stalls
fh = fcn_INTERNAL_newFigure([6 3.9]); layout = tiledlayout(fh,2,2,'TileSpacing','compact','Padding','compact');
for m = 1:M
    ah = nexttile(layout); fcn_INTERNAL_drawMap(ah, results.maps(m), solid);
    H = fcn_INTERNAL_usable(results.maps(m).graphs(1), results.radius);
    h1 = fcn_INTERNAL_drawGraph(ah, H.nodes, H.edges, blue, 1.2);
    R = results.runs{m,1}; stalls = vertcat(R([R.reason]==2).firstStall);
    if isempty(stalls), stalls = [NaN NaN]; end
    h2 = plot(ah, stalls(:,1), stalls(:,2), 'o','MarkerSize',4,'MarkerFaceColor',orange,'MarkerEdgeColor','w','LineWidth',0.3);
    title(ah, sprintf('%s: %d of %d stall', results.maps(m).name, sum([R.reason]==2), numel(R)),'FontWeight','normal','FontSize',8,'Color',ink);
end
lg = legend(ah,[h1 h2],{'hallways of the skeleton','where the plain field stalls'},'Orientation','horizontal','FontSize',8,'Box','off'); lg.Layout.Tile = 'south';
fcn_INTERNAL_saveFigure(fh, imageFolder, 'maps');

% 2. One pair behind the U rack: the first where the plain field stalls inside the rack
i = fcn_INTERNAL_examplePair(results);
fh =fcn_INTERNAL_newFigure([6 4]); layout = tiledlayout(fh,1,1,'Padding','compact'); ah = nexttile(layout);
fcn_INTERNAL_drawMap(ah, results.maps(4), solid);
fcn_INTERNAL_drawGraph(ah, results.maps(4).graphs(1).nodes, results.maps(4).graphs(1).edges, [0.72 0.72 0.72], 0.8);
wanted = [3 7 4 1]; colours = {violet, aqua, blue, orange}; handles = gobjects(1,4); labels = cell(1,4);
for j = 1:4
    run_ = results.runs{4,wanted(j)}(i);
    handles(j) = plot(ah, run_.path(:,1), run_.path(:,2), '-','Color',colours{j},'LineWidth',2);
    if run_.reached, labels{j} = sprintf('%s, %.1f m', names{wanted(j)}, run_.length); elseif run_.reason==4, labels{j} = sprintf('%s, gives up after %.0f m', names{wanted(j)}, run_.length); else, labels{j} = sprintf('%s, stalls', names{wanted(j)}); end
end
plot(ah, results.runs{4,1}(i).path(end,1), results.runs{4,1}(i).path(end,2), 'x','Color',orange,'MarkerSize',12,'LineWidth',2.5);
pair = results.pairs{4}(i,:);
plot(ah, pair([1 3]), pair([2 4]), 'o','MarkerFaceColor',ink,'MarkerEdgeColor','w','MarkerSize',8);
text(ah, pair(1)+0.4, pair(2)-0.3, 'start','FontSize',9,'Color',ink); text(ah, pair(3)+0.4, pair(4)+0.3, 'goal','FontSize',9,'Color',ink);
legend(ah, handles, labels,'NumColumns',2,'FontSize',9,'Box','off','Location','southoutside');
fcn_INTERNAL_saveFigure(fh, imageFolder, 'example');

% 3. Goals reached, all pairs, with 95% intervals
fh = fcn_INTERNAL_newFigure([6 3.4]); ah = axes(fh); hold(ah,'on');
for k = 1:K
    R = [results.runs{:,k}]; n = numel(R); ok = sum([R.reached]);
    [low, high] = fcn_INTERNAL_wilson(ok, n);
    plot(ah, 100*[low high], [k k], '-','Color',blue,'LineWidth',2);
    plot(ah, 100*ok/n, k, 'o','MarkerSize',8,'MarkerFaceColor',blue,'MarkerEdgeColor','w');
    text(ah, 103, k, sprintf('%.1f%%', 100*ok/n),'FontSize',9,'Color',ink,'Clipping','off');
end
fcn_INTERNAL_methodAxis(ah, names, softInk); xlim(ah,[0 100]); xlabel(ah,sprintf('goals reached, %% of %d pairs (line: 95%% interval)', n),'Color',softInk);
set(ah,'Position',[0.30 0.17 0.58 0.79]);
fcn_INTERNAL_saveFigure(fh, imageFolder, 'reached');

% 4. Length and smallest clearance where the plain field stalls, for the methods that reach all those goals
R = [results.runs{:,1}]; hard = ~[R.reached];
complete = find(arrayfun(@(k) all(fcn_INTERNAL_reachedOf(results.runs(:,k), hard)), 1:K));
fh = fcn_INTERNAL_newFigure([6 2.8]); layout = tiledlayout(fh,1,2,'TileSpacing','compact','Padding','compact');
fields = {'ratio','minClearance'}; axisLabels = {'path length / shortest possible','smallest clearance, m'};
for f = 1:2
    ah = nexttile(layout); hold(ah,'on');
    for j = 1:numel(complete)
        R = [results.runs{:,complete(j)}]; x = [R(hard).(fields{f})];
        plot(ah, [fcn_INTERNAL_share(x,0.25) fcn_INTERNAL_share(x,0.75)], [j j], '-','Color',blue,'LineWidth',2);
        plot(ah, median(x), j, 'o','MarkerSize',8,'MarkerFaceColor',blue,'MarkerEdgeColor','w');
    end
    fcn_INTERNAL_methodAxis(ah, names(complete), softInk); xlabel(ah, axisLabels{f},'Color',softInk);
    if f==1, xlim(ah,[0.95 Inf]); else, yticklabels(ah,{}); xlim(ah,[0.15 Inf]); xline(ah, results.radius,'-','Color',softInk); text(ah,results.radius+0.01,0.55,'robot radius','FontSize',8,'Color',softInk); end
end
title(layout, sprintf('Median and middle half, on the %d pairs where the plain field stalls', sum(hard)),'FontSize',9,'Color',ink);
fcn_INTERNAL_saveFigure(fh, imageFolder, 'lengthClearance');

% 5. How much the field settings matter
fh = fcn_INTERNAL_newFigure([6 3]); layout = tiledlayout(fh,1,3,'TileSpacing','compact','Padding','compact');
shown = [1 4 6];
for j = 1:3
    T = results.tuning(shown(j)); ah = nexttile(layout);
    x = unique(T.grid(:,2)); y = unique(T.grid(:,1));
    Z = 100*reshape(T.reach, numel(y), numel(x));
    imagesc(ah, Z, [0 100]); shades = [1 1 1] + (0:63)'/63.*([15 74 150]/255-1); colormap(ah, shades);
    for a = 1:numel(y)
        for b = 1:numel(x)
            if Z(a,b)>55, c = [1 1 1]; else, c = ink; end
            text(ah, b, a, sprintf('%.1f',Z(a,b)),'HorizontalAlignment','center','FontSize',9,'Color',c);
        end
    end
    set(ah,'XTick',1:numel(x),'XTickLabel',compose('%g',x),'YTick',1:numel(y),'YTickLabel',compose('%g',y),'FontSize',9,'XColor',softInk,'YColor',softInk,'TickLength',[0 0]);
    title(ah, T.name,'FontWeight','normal','FontSize',9,'Color',ink); xlabel(ah,'repulsion range, m');
    if j==1, ylabel(ah,'repulsion strength'); else, yticklabels(ah,{}); end
end
title(layout,'Goals reached on the tuning pairs, %','FontSize',9,'Color',ink);
fcn_INTERNAL_saveFigure(fh, imageFolder, 'settings');

% 6. The weighted hallways
W = results.weighted; v = W(1).loop;
fh = fcn_INTERNAL_newFigure([6 4.4]); layout = tiledlayout(fh,1,1,'Padding','compact'); ah = nexttile(layout); hold(ah,'on'); axis(ah,'equal','off');
plot(ah, v(:,1), v(:,2), '-','Color',ink,'LineWidth',1);
for j = find(W(1).isHeavy)', h3 = plot(ah, v(j:j+1,1), v(j:j+1,2), '-','Color',ink,'LineWidth',4); end
h1 = fcn_INTERNAL_drawGraph(ah, W(1).nodes, W(1).edges, blue, 1.5);
h2 = fcn_INTERNAL_drawGraph(ah, W(2).nodes, W(2).edges, orange, 1.5);
lg = legend(ah,[h1 h2 h3],{'hallways, all weights 1','hallways, heavy walls weight 2','heavy walls'},'NumColumns',3,'FontSize',9,'Box','off'); lg.Layout.Tile = 'south';
fcn_INTERNAL_saveFigure(fh, imageFolder, 'weighted');
end % Ends fcn_INTERNAL_figures

%% fcn_INTERNAL_reachedOf
function ok = fcn_INTERNAL_reachedOf(runsOfMethod, which)
% Whether each chosen pair's goal was reached, over all maps
R = [runsOfMethod{:}]; ok = [R(which).reached];
end % Ends fcn_INTERNAL_reachedOf

%% fcn_INTERNAL_newFigure
function fh = fcn_INTERNAL_newFigure(sizeInches)
% A hidden white figure of a fixed size
fh = figure('Visible','off','Units','inches','Position',[1 1 sizeInches],'Color','w','Name','Claude: potential fields');
end % Ends fcn_INTERNAL_newFigure

%% fcn_INTERNAL_saveFigure
function fcn_INTERNAL_saveFigure(fh, imageFolder, name)
% Saves the figure for the results file, and closes it
exportgraphics(fh, fullfile(imageFolder,['VSkel_study_potentialFields_' name '.png']), 'Resolution', 300);
close(fh);
end % Ends fcn_INTERNAL_saveFigure

%% fcn_INTERNAL_drawMap
function fcn_INTERNAL_drawMap(ah, map, solid)
% The solid parts in gray: a frame round the outline, and the holes
hold(ah,'on'); axis(ah,'equal','off');
low = min(map.A)-0.3; high = max(map.A)+0.3;
frame = polyshape([low; high(1) low(2); high; low(1) high(2)]);
plot(ah, subtract(frame, map.poly), 'FaceColor',solid,'FaceAlpha',1,'EdgeColor',[0.45 0.45 0.45],'LineWidth',0.5);
end % Ends fcn_INTERNAL_drawMap

%% fcn_INTERNAL_drawGraph
function h = fcn_INTERNAL_drawGraph(ah, nodes, edges, colour, width)
% Every edge in one line object, broken by NaN
x = [nodes(edges(:,1),1) nodes(edges(:,2),1) nan(size(edges,1),1)]';
y = [nodes(edges(:,1),2) nodes(edges(:,2),2) nan(size(edges,1),1)]';
h = plot(ah, x(:), y(:), '-','Color',colour,'LineWidth',width);
end % Ends fcn_INTERNAL_drawGraph

%% fcn_INTERNAL_methodAxis
function fcn_INTERNAL_methodAxis(ah, names, softInk)
% Methods down the side, first at the top, with a light grid
set(ah,'YDir','reverse','YLim',[0.4 numel(names)+0.6],'YTick',1:numel(names),'YTickLabel',names,'FontSize',9,'XColor',softInk,'YColor',softInk, ...
    'XGrid','on','GridColor',[0.9 0.9 0.9],'GridAlpha',1,'TickLength',[0 0],'Box','off');
end % Ends fcn_INTERNAL_methodAxis
