% script_study_VSkel_neighbourClipW055.m
% A research study (drafted with Claude, 2026-12-26; card #3, W055, Q150 A,
% D070): a shape is cut into convex pieces from its inward (reflex)
% corners. Do the pieces glue back into the exact skeleton when each is
% clipped by its own moved walls and by its neighbours' moved walls that can
% reach it?
%
% Words used here:
%   wall    one straight edge of the outline or of a hole, inside on its left
%   cut     a line from an inward corner along its bisector, to where it stops
%   reach   the strip a wall sweeps straight inward; beside an inward corner
%           the strip's side follows that corner's cut to its end
%   height  the cut distance at which a point is swept by a wall
% A rule gives a height at every point. It is compared with the library's
% skeleton (fcn_VSkel_polytopeFindVertexSkeleton): at every corner position
% of every depth, at random points, and, for rule R6, event by event, with
% the events found from the rule alone.
%
% Question, rules and failure criteria, written before the first run, and
% the results: section 6 of
% Documents/Documentation_VertexSkeleton_research_convexPieces.md.
% Not on the path. Run from MATLAB with run('<repo>/Studies/script_study_VSkel_neighbourClipW055.m').
% Writes neighbourClipW055.txt and .mat in the temporary folder VSkel_Studies,
% and two figures into the repo's Images/ folder.
studyRun_main();
function studyRun_main()
repoRoot = fileparts(fileparts(mfilename('fullpath'))); % this file is in <repo>/Studies
outputFolder = fullfile(tempdir,'VSkel_Studies');
if ~isfolder(outputFolder), mkdir(outputFolder); end
imageFolder = fullfile(repoRoot,'Images');
% As an outside check of another version of the skeleton code (Sean, Q197 A):
% set the environment variable VSKEL_STUDY_FUNCTIONS to that version's
% Functions folder. The log then gets its own name, and no figure is drawn
functionsFolder = getenv('VSKEL_STUDY_FUNCTIONS'); logName = 'neighbourClipW055_check';
flagIsCheck = ~isempty(functionsFolder);
if ~flagIsCheck, functionsFolder = fullfile(repoRoot,'Functions'); logName = 'neighbourClipW055'; end
addpath(fullfile(repoRoot,'Functions')); addpath(functionsFolder); % the version checked goes in front
fid = fopen(fullfile(outputFolder,[logName '.txt']),'w','n','UTF-8');
fprintf(fid,'Skeleton code: %s\n',which('fcn_VSkel_polytopeFindVertexSkeleton'));
closeFile = onCleanup(@() fclose(fid)); %#ok<NASGU>
warningState = warning('off','all');
restoreWarnings = onCleanup(@() warning(warningState)); %#ok<NASGU>
fprintf(fid,'%s\n',char(datetime('now','Format','yyyy-MM-dd HH:mm')));

% ---------- EDIT HERE: shapes, seeds and tolerances ----------
seeds = 1:40;                                    % for each random kind
leftOut = {'single point','single line'};        % nothing to cut
NrandomPoints = 1000;                            % per shape
tolHeight = 1e-9;                                % heights and event times, as a share of the size
tolPlace  = 1e-7;                                % event places, as a share of the size
ruleNames = {'R1','R2','R3','R4','R5','R6','byLength','noRelaunch'};
% Two tips that meet at one moment, (5,5) moving sideways, and leave a new
% inward corner on their left
leaningTips = {[0 0; 5.8 0; 5 4; 8.2 0; 12 0; 12 10; 8.2 10; 5 6; 5.8 10; 0 10; 0 0]};
turnedBy = 20;                                   % degrees, for the turned shapes
nearMisses = 10.^(-3:-1:-13);                    % one leaning tip moved up by this much
% ---------- end of EDIT HERE ----------

cases = struct('name',{},'kind',{},'loops',{});
names = fcn_VSkel_loadTestShape('list');
for ith_name = 1:numel(names)
    if any(strcmp(names{ith_name},leftOut)), continue, end
    if startsWith(names{ith_name},'random')
        for seed = seeds
            cases(end+1) = struct('name',sprintf('%s %d',names{ith_name},seed),'kind',names{ith_name}, ...
                'loops',{fcn_VSkel_loadTestShape(names{ith_name},Seed=seed)}); %#ok<AGROW>
        end
    else
        cases(end+1) = struct('name',names{ith_name},'kind','named','loops',{fcn_VSkel_loadTestShape(names{ith_name})}); %#ok<AGROW>
    end
end
cases(end+1) = struct('name','leaning tips meet','kind','named','loops',{leaningTips});
% Added after the first run: every named shape turned, so that events at one
% moment are equal only to rounding, and near misses of the leaning tips
turn = [cosd(turnedBy) sind(turnedBy); -sind(turnedBy) cosd(turnedBy)];
for ith_case = find(strcmp({cases.kind},'named'))
    cases(end+1) = struct('name',[cases(ith_case).name ', turned'],'kind','named, turned', ...
        'loops',{cellfun(@(p) p*turn, cases(ith_case).loops,'UniformOutput',false)}); %#ok<AGROW>
end
for miss = nearMisses
    missed = leaningTips; missed{1}(8,:) = missed{1}(8,:) + [0 miss];
    cases(end+1) = struct('name',sprintf('leaning tips, off by %.0e',miss),'kind','near miss','loops',{missed}); %#ok<AGROW>
end

results = struct([]);
for ith_case = 1:numel(cases)
    [cleanLoops, loopInfo] = fcn_VSkel_polytopeCleanLoops(cases(ith_case).loops, FigNum=-1);
    if ~iscell(cleanLoops), cleanLoops = {cleanLoops}; end
    for ith_piece = 1:max(loopInfo.PieceOfLoop)
        loops = cleanLoops(loopInfo.PieceOfLoop==ith_piece);
        try
            r = fcn_INTERNAL_study(loops, ruleNames, NrandomPoints, ith_case, tolHeight, tolPlace);
        catch problem
            fprintf(fid,'%-34s STOPPED: %s (%s line %d)\n', cases(ith_case).name, problem.message, problem.stack(1).name, problem.stack(1).line);
            continue
        end
        r.name = cases(ith_case).name; r.kind = cases(ith_case).kind; r.loops = loops;
        results = [results r]; %#ok<AGROW>
        fprintf(fid,['%-34s walls %3d holes %d reflex %3d | pieces %3d convex %d area ok %d | corner error R1-R6 %s | by length %7.0e, no relaunch %7.0e | ' ...
            'random-point error R5 %7.0e R6 %7.0e no relaunch %7.0e, uncovered %d | events library %3d rule %3d unmatched %d+%d place %7.0e time %7.0e | nudge seen %7.0e | relaunches %d | shape at one cut %7.0e\n'], ...
            r.name, r.Nwalls, numel(loops)-1, r.Nreflex, r.Npieces, r.allConvex, r.areaOk, sprintf('%7.0e ',r.cornerError(1:6)), r.cornerError(7), r.cornerError(8), ...
            r.pointError(5), r.pointError(6), r.pointError(8), r.Nuncovered, r.NeventsLibrary, r.NeventsRule, r.NonlyLibrary, r.NonlyRule, r.eventPlace, r.eventTime, r.nudgeSeen, r.Nrelaunch, max(r.shapeError));
    end
end

% Summary by kind of shape
corner = vertcat(results.cornerError); point = vertcat(results.pointError);
exact = corner<=tolHeight & point<=tolHeight;
eventsMatch = [results.NonlyLibrary]'==0 & [results.NonlyRule]'==0 & [results.eventTime]'<=tolHeight & [results.eventPlace]'<=tolPlace;
kinds = unique({results.kind},'stable');
fprintf(fid,'\nExact shapes (corners and random points within %g of the size), by rule: %s\n', tolHeight, strjoin(ruleNames,' '));
for ith_kind = 1:numel(kinds)+2
    if ith_kind<=numel(kinds), use = strcmp({results.kind},kinds{ith_kind})'; label = kinds{ith_kind};
    elseif ith_kind==numel(kinds)+1, use = true(numel(results),1); label = 'all';
    else, use = [results.Nreflex]'>0; label = 'all with inward corners';
    end
    fprintf(fid,'%-26s of %3d: %s | R6 events match one to one: %d\n', label, sum(use), sprintf('%4d ',sum(exact(use,:),1)), sum(eventsMatch(use)));
end
fprintf(fid,'Area wrongly in or out at 1/4 and 1/2 of the final cut, worst shape (%%): R1 %s | R5 %s | R6 %s\n', ...
    mat2str(100*max(fcn_INTERNAL_stack(results,1),[],1),3), mat2str(100*max(fcn_INTERNAL_stack(results,5),[],1),3), mat2str(100*max(fcn_INTERNAL_stack(results,6),[],1),3));
fprintf(fid,'Totals: corner positions compared %d, events compared %d, random points %d\n', sum([results.Ncorners]), sum([results.NeventsLibrary]), NrandomPoints*numel(results));

% The numbers the results section quotes
notExact = find(~exact(:,6) | ~eventsMatch);
fprintf(fid,'Shapes where R6 or its events miss: %s\n', strjoin([{results(notExact).name} {'(end)'}],'; '));
fprintf(fid,'R6 over the exact shapes: worst corner error %.1e, worst random-point error %.1e, worst event place %.1e, worst event time %.1e\n', ...
    max(corner(exact(:,6),6)), max(point(exact(:,6),6)), max([results(eventsMatch).eventPlace]), max([results(eventsMatch).eventTime]));
fprintf(fid,'Shape at one cut, no skeleton (%d cuts, events included), difference in area / size^2: worst %.1e, shapes over 1e-9: %d\n', ...
    sum([results.NcutsTried]), max([results.shapeError]), sum([results.shapeError]>1e-9));
fprintf(fid,'Pieces all convex: %d of %d shapes; areas add up: %d; random points not covered: %d\n', sum([results.allConvex]), numel(results), sum([results.areaOk]), sum([results.Nuncovered]));
for k = notExact'
    fprintf(fid,'   %-28s R6 error %.1e, event time %.1e; the library''s own corners are off their walls by %.1e\n', ...
        results(k).name, max(corner(k,6),point(k,6)), results(k).eventTime, results(k).libraryDrift);
end
fprintf(fid,'Largest error of each rule: %s\n', sprintf('%.1e ',max(max(corner,point),[],1)));
unseen = [results.nudgeSeen]<1e-7;
fprintf(fid,'Nudge control: seen on %d of %d shapes; not on: %s\n', sum(~unseen), numel(results), strjoin([{results(unseen).name} {'(end)'}],'; '));
fprintf(fid,'Shapes with a relaunch: %s\n', strjoin([{results([results.Nrelaunch]>0).name} {'(end)'}],'; '));
fprintf(fid,'Shapes where R6 without the relaunch misses: %s\n', strjoin([{results(~exact(:,8)).name} {'(end)'}],'; '));

% Rough times (other MATLAB runs may share the computer)
fprintf(fid,'\nRough times, ms, median of 5 runs\n');
for name = {'L, unequal widths','showcase floor plan','showcase warehouse','drawn horse','single bush','random bush 1'}
    r = results(find(strcmp({results.name},name{1}),1));
    t = nan(5,4);
    for k = 1:5
        tic; [cuts, ~] = fcn_VSkel_polytopeFindVertexSkeleton(r.loops, FigNum=-1); t(k,1) = 1e3*toc;
        tic; walls = fcn_INTERNAL_walls(r.loops); tracks = fcn_INTERNAL_cuts(walls,'time',true); reach = fcn_INTERNAL_reach(walls,tracks); t(k,2) = 1e3*toc;
        tic; fcn_VSkel_shapeAtCutDirect(r.loops, cuts(end)/4, FigNum=-1); t(k,3) = 1e3*toc;
        tic; fcn_INTERNAL_events(walls, reach, r.loops, r.size); t(k,4) = 1e3*toc;
    end
    t = median(t,1);
    fprintf(fid,'%-22s walls %2d | library skeleton %6.1f | cuts and reach %6.2f | shape at one cut %6.2f | all events, every triple of walls %6.1f\n', name{1}, r.Nwalls, t);
end
save(fullfile(outputFolder,[logName '.mat']),'results','ruleNames');

if ~flagIsCheck
    fcn_INTERNAL_figurePieces(results, fullfile(imageFolder,'VSkel_research_convex_neighbourPieces.png'));
    fcn_INTERNAL_figureErrors(results, fullfile(imageFolder,'VSkel_research_convex_neighbourErrors.png'));
end
fprintf(fid,'%s done\n',char(datetime('now','Format','yyyy-MM-dd HH:mm')));
end

%% Functions follow

%% fcn_INTERNAL_study
function r = fcn_INTERNAL_study(loops, ruleNames, Npoints, seed, tolHeight, tolPlace)
% Everything measured on one connected shape (outer loop, then holes)
allPoints = vertcat(loops{:});
shapeSize = max(max(allPoints,[],1) - min(allPoints,[],1));
tol = 1e-9*shapeSize;
walls = fcn_INTERNAL_walls(loops);
r.size = shapeSize; r.Nwalls = size(walls.A,1); r.Nreflex = sum(walls.isReflex);

% The library's skeleton: every corner position, the events, the heights
[cuts, skeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
[corners, events, strips, lastArea] = fcn_INTERNAL_library(cuts, skeleton, shapeSize);
points = fcn_INTERNAL_randomPoints(loops, Npoints, seed);
libraryHeight = fcn_INTERNAL_stripHeights(points, strips, tol);
r.Nuncovered = sum(isinf(libraryHeight)); r.Ncorners = size(corners,1);

% The three ways to stop the cuts, the pieces they leave, and the reaches
tracksIndex  = fcn_INTERNAL_cuts(walls,'index',false);
tracksTime   = fcn_INTERNAL_cuts(walls,'time',true);
tracksLength = fcn_INTERNAL_cuts(walls,'length',true);
tracksPlain  = fcn_INTERNAL_cuts(walls,'time',false);
piecesIndex  = fcn_INTERNAL_pieces(walls, tracksIndex, tol);
piecesTime   = fcn_INTERNAL_pieces(walls, tracksTime, tol);
reachIndex   = fcn_INTERNAL_reach(walls, tracksIndex);
reachTime    = fcn_INTERNAL_reach(walls, tracksTime);
r.Nrelaunch  = sum([tracksTime.parent]>0);
% The shape at one cut, built without a skeleton, against the library's
% (fcn_VSkel_shapeAtCutDirect, which grew out of this study), by area: at
% 1/4, 1/2 and 3/4 of the last cut with area, and at the cut of every event
stored = fcn_VSkel_storeSkeleton(cuts, skeleton, FigNum=-1);
cutsToTry = [lastArea*[0.25; 0.5; 0.75]; cuts(cuts>0 & cuts<=lastArea)]; r.shapeError = 0; r.NcutsTried = numel(cutsToTry);
for t = cutsToTry'
    areaDifference = fcn_INTERNAL_outlineArea(fcn_VSkel_shapeAtCut(stored,t,FigNum=-1)) - fcn_INTERNAL_outlineArea(fcn_VSkel_shapeAtCutDirect(loops,t,FigNum=-1));
    r.shapeError = max(r.shapeError, abs(areaDifference)/shapeSize^2);
end
r.Npieces    = numel(piecesTime);
r.allConvex  = all([piecesTime.isConvex]) && all([piecesIndex.isConvex]);
trueArea     = sum(cellfun(@(p) 0.5*sum(p(1:end-1,1).*p(2:end,2)-p(2:end,1).*p(1:end-1,2)), loops));
r.areaOk     = abs(sum([piecesTime.area])-trueArea)<1e-8*shapeSize^2 && abs(sum([piecesIndex.area])-trueArea)<1e-8*shapeSize^2;

% The height each rule gives, at the library's corners and at random points
rules = {@(X) fcn_INTERNAL_pieceHeights(X,walls,piecesIndex,reachIndex,'own',tol), ...
         @(X) fcn_INTERNAL_pieceHeights(X,walls,piecesIndex,reachIndex,'neighbourLines',tol), ...
         @(X) fcn_INTERNAL_pieceHeights(X,walls,piecesIndex,reachIndex,'neighbourReach',tol), ...
         @(X) fcn_INTERNAL_pieceHeights(X,walls,piecesIndex,reachIndex,'allReach',tol), ...
         @(X) fcn_INTERNAL_pieceHeights(X,walls,piecesTime,reachTime,'neighbourReach',tol), ...
         @(X) fcn_INTERNAL_reachHeights(X,walls,reachTime,tol), ...
         @(X) fcn_INTERNAL_reachHeights(X,walls,fcn_INTERNAL_reach(walls,tracksLength),tol), ...
         @(X) fcn_INTERNAL_reachHeights(X,walls,fcn_INTERNAL_reach(walls,tracksPlain),tol)};
good = ~isinf(libraryHeight);
r.cornerError = nan(1,numel(ruleNames)); r.pointError = r.cornerError; r.wrongShare = nan(numel(ruleNames),2);
for ith_rule = 1:numel(ruleNames)
    r.cornerError(ith_rule) = max(abs(rules{ith_rule}(corners(:,1:2)) - corners(:,3)))/shapeSize;
    ruleHeight = rules{ith_rule}(points);
    r.pointError(ith_rule) = max(abs(ruleHeight(good) - libraryHeight(good)))/shapeSize;
    for k = 1:2
        t = lastArea*k/4;
        r.wrongShare(ith_rule,k) = mean((ruleHeight(good)>t) ~= (libraryHeight(good)>t));
    end
end

% How far the library's own corners sit from the walls they came from: each
% must be at a distance equal to its cut from two of the starting walls.
% This uses neither the cuts nor the reach
offWall = sort(abs(fcn_INTERNAL_wallHeights(corners(:,1:2),walls,reachTime,tol) - corners(:,3)),2);
r.libraryDrift = max(offWall(:,2))/shapeSize;

% Control (c): the longest wall moved inward by 1e-6 of the size
nudged = walls; [~, w] = max(walls.L);
nudged.A(w,:) = nudged.A(w,:) + 1e-6*shapeSize*walls.N(w,:);
nudgedHeight = fcn_INTERNAL_reachHeights(points,nudged,reachTime,tol);
r.nudgeSeen = max(abs(nudgedHeight(good) - libraryHeight(good)))/shapeSize;

% Events found from rule R6 alone, matched with the library's
ruleEvents = fcn_INTERNAL_events(walls, reachTime, loops, shapeSize);
r.NeventsLibrary = size(events,1); r.NeventsRule = size(ruleEvents,1);
[onlyLibrary, place, time] = fcn_INTERNAL_match(events, ruleEvents, tolPlace*shapeSize);
onlyRule = fcn_INTERNAL_match(ruleEvents, events, tolPlace*shapeSize);
r.NonlyLibrary = sum(onlyLibrary); r.NonlyRule = sum(onlyRule);
r.eventPlace = max([place(~onlyLibrary); 0])/shapeSize; r.eventTime = max([time(~onlyLibrary); 0])/shapeSize;
r.unmatched = [events(onlyLibrary,:); ruleEvents(onlyRule,:)];
r.tolHeight = tolHeight;
r.tracksIndex = tracksIndex; r.tracksTime = tracksTime; r.piecesTime = piecesTime; r.skeletonLines = fcn_INTERNAL_lines(cuts, skeleton);
end % Ends fcn_INTERNAL_study

%% fcn_INTERNAL_walls
function walls = fcn_INTERNAL_walls(loops)
% The walls of all loops: start A, end B, unit direction E, inward normal N,
% length L, and the wall that follows each one round its loop
walls = struct('A',zeros(0,2),'B',zeros(0,2),'next',zeros(0,1));
for ith_loop = 1:numel(loops)
    open = loops{ith_loop}(1:end-1,:); n = size(open,1); before = size(walls.A,1);
    walls.A = [walls.A; open]; walls.B = [walls.B; open([2:n 1],:)];
    walls.next = [walls.next; before+[2:n 1]'];
end
D = walls.B - walls.A;
walls.L = vecnorm(D,2,2); walls.E = D./walls.L; walls.N = [-walls.E(:,2) walls.E(:,1)];
% isReflex(w): the corner at the END of wall w is an inward (reflex) corner
F = walls.E(walls.next,:);
walls.isReflex = walls.E(:,1).*F(:,2) - walls.E(:,2).*F(:,1) < -1e-12;
end % Ends fcn_INTERNAL_walls

%% fcn_INTERNAL_cuts
function tracks = fcn_INTERNAL_cuts(walls, order, flagRelaunch)
% The cuts from the inward corners along their bisectors. Each cut moves as
% the corner does (u, for a cut of 1) over the shape as it was at the start.
%   order 'time':   a cut stops at a wall, or where another cut got first
%   order 'length': as 'time', but every cut moves at speed 1 (a control)
%   order 'index':  cuts drawn one after another in corner order, each to
%                   the first wall or earlier cut (as in the W047 study)
% flagRelaunch: when cuts meet at one moment and leave a new inward corner,
% a new cut starts there (Huber and Held's addition)
reflex = find(walls.isReflex)';
tracks = struct('p',{},'u',{},'in',{},'out',{},'h0',{},'len',{},'q',{},'h1',{},'parent',{},'c0',{},'rate',{});
for w = reflex, tracks(end+1) = newTrack(walls.B(w,:), w, walls.next(w), 0, 0, 0); end %#ok<AGROW>
sizeHere = max(max(walls.A)-min(walls.A)); tolPlace = 1e-9*sizeHere; tolClock = 1e-10*sizeHere;
if strcmp(order,'index')
    keep = true(1,numel(tracks));
    for i = 1:numel(tracks)
        for j = find(keep(1:i-1))   % already resolved by an earlier cut that ended here?
            if norm(tracks(j).q-tracks(i).p)<tolPlace && cross2(walls.E(tracks(i).in,:),-tracks(j).u)>=-1e-9 && cross2(tracks(j).u,walls.E(tracks(i).out,:))>=-1e-9
                keep(i) = false;
            end
        end
        if ~keep(i), continue, end
        best = wallHit(tracks(i));
        for j = find(keep(1:i-1))
            [a,b] = crossing(tracks(i),tracks(j));
            if a*norm(tracks(i).u)>tolPlace && b>=-tolPlace && b<=tracks(j).len+tolPlace/norm(tracks(j).u), best = min(best,a); end
        end
        tracks(i) = stop(tracks(i),best);
    end
    tracks = tracks(keep);
    return
end
alive = true(1,numel(tracks)); dividers = zeros(0,4);
while any(alive)
    n = numel(tracks); reachAt = inf(1,n); clock = inf(1,n);
    for i = find(alive)
        best = wallHit(tracks(i)); ti = tracks(i);
        for j = [1:i-1 i+1:n]
            tj = tracks(j);
            [a,b] = crossing(ti,tj);
            if isinf(a), continue, end
            onTrack = b>=-tolPlace/norm(tj.u) && b<=tj.len+tolPlace/norm(tj.u);
            if a*norm(ti.u)>tolPlace && onTrack && ti.c0+a*ti.rate >= tj.c0+b*tj.rate-tolClock, best = min(best,a); end
        end
        reachAt(i) = best; clock(i) = ti.c0 + best*ti.rate;
    end
    now = min(clock); stopping = find(clock<=now+tolClock);
    if isinf(now), error('A cut never stops.'); end
    for i = stopping, tracks(i) = stop(tracks(i),reachAt(i)); alive(i) = false; end
    if numel(stopping)>1
        done = false(1,numel(stopping));
        for k = 1:numel(stopping)
            if done(k), continue, end
            same = vecnorm(vertcat(tracks(stopping).q)-tracks(stopping(k)).q,2,2)'<10*tolPlace;
            done(same) = true; group = stopping(same);
            if numel(group)<2, continue, end
            back = -vertcat(tracks(group).u); angle = atan2(back(:,2),back(:,1));
            for g = 1:numel(group)
                turn = mod(angle(g)-angle,2*pi); turn(g) = inf;       % clockwise from this cut
                [~,h] = min(turn);
                in = tracks(group(g)).in; out = tracks(group(h)).out;
                if turn(h)<=pi+1e-9, continue, end      % no inward corner fits in this gap
                if flagRelaunch && cross2(walls.E(in,:),walls.E(out,:))<-1e-9
                    tracks(end+1) = newTrack(tracks(group(g)).q, in, out, tracks(group(g)).h1, now, group(g)); %#ok<AGROW>
                    alive(end+1) = true; %#ok<AGROW>
                else
                    middle = angle(g)-turn(h)/2;
                    dividers(end+1,:) = [tracks(group(g)).q cos(middle) sin(middle)]; %#ok<AGROW>
                end
            end
        end
    end
end
% Where the cuts met but left no inward corner, a piece can still be bent
% there. A dividing line splits it into convex pieces; it changes no reach
% and stops no cut
for k = 1:size(dividers,1)
    t = struct('p',dividers(k,1:2),'u',dividers(k,3:4),'in',0,'out',0,'h0',0,'len',inf,'q',dividers(k,1:2),'h1',0,'parent',0,'c0',0,'rate',1);
    best = wallHit(t);
    for j = 1:numel(tracks)
        [a,b] = crossing(t,tracks(j)); near = tolPlace/norm(tracks(j).u);
        if a>tolPlace && b>=-near && b<=tracks(j).len+near, best = min(best,a); end
    end
    tracks(end+1) = stop(t,best); %#ok<AGROW>
end

    function t = newTrack(p, in, out, h0, c0, parent)
        n1 = walls.N(in,:); n2 = walls.N(out,:);
        t = struct('p',p,'u',(n1+n2)/(1+n1*n2'),'in',in,'out',out,'h0',h0,'len',inf,'q',p,'h1',h0,'parent',parent,'c0',c0,'rate',1);
        if strcmp(order,'length'), t.rate = norm(t.u); end
    end
    function t = stop(t, a)
        t.len = a; t.q = t.p + a*t.u; t.h1 = t.h0 + a;
    end
    function a = wallHit(t)
        % How long until the cut meets a wall of the starting shape
        down = walls.N*t.u'; ahead = sum((walls.A - t.p).*walls.N,2)./down;
        along = sum((t.p + ahead.*t.u - walls.A).*walls.E,2);
        ok = abs(down)>1e-12 & ahead*norm(t.u)>tolPlace & along>=-tolPlace & along<=walls.L+tolPlace;
        if t.in>0, ok([t.in t.out]) = false; end         % a dividing line has no walls of its own
        a = min([ahead(ok); inf]);
    end
    function [a,b] = crossing(ti,tj)
        % Where two cuts cross, as the time along each; head-on cuts meet
        % where their clocks agree
        gap = tj.p-ti.p; d = cross2(ti.u,tj.u);
        if abs(d)>1e-12*norm(ti.u)*norm(tj.u)
            a = cross2(gap,tj.u)/d; b = cross2(gap,ti.u)/d;
        elseif abs(cross2(gap,ti.u))<tolPlace*norm(ti.u) && ti.u*tj.u'<0 && gap*ti.u'>0
            G = norm(gap); vi = norm(ti.u); vj = norm(tj.u);
            if strcmp(order,'index') || ti.in==0, b = tj.len;
            else, b = min(tj.len,(ti.c0-tj.c0+G/vi*ti.rate)/(tj.rate+vj/vi*ti.rate)); b = max(b,0);
            end
            a = (G-b*vj)/vi;
        else
            a = inf; b = inf;
        end
    end
end % Ends fcn_INTERNAL_cuts

%% cross2
function c = cross2(a,b)
c = a(1)*b(2)-a(2)*b(1);
end % Ends cross2

%% fcn_INTERNAL_reach
function reach = fcn_INTERNAL_reach(walls, tracks)
% Each wall's reach: the left and right ends of its strip along the wall,
% as lists of [height, position along the wall]. Past the last row the
% strip's side runs square to the wall.
n = size(walls.A,1);
reach = struct('left',cell(n,1),'right',[]);
for w = 1:n, reach(w).left = [0 0]; reach(w).right = [0 walls.L(w)]; end
for k = 1:numel(tracks)     % a relaunched cut always comes after its parent
    t = tracks(k);
    if t.in==0, continue, end                           % a dividing line
    reach(t.in).right(end+1,:) = [t.h1, (t.q-walls.A(t.in,:))*walls.E(t.in,:)'];
    reach(t.out).left(end+1,:) = [t.h1, (t.q-walls.A(t.out,:))*walls.E(t.out,:)'];
end
end % Ends fcn_INTERNAL_reach

%% fcn_INTERNAL_wallHeights
function [H, inside] = fcn_INTERNAL_wallHeights(X, walls, reach, tol)
% H(i,w): distance of point i from the line of wall w; inside(i,w): point i
% is within reach of wall w
n = size(walls.A,1);
H = X*walls.N' - sum(walls.A.*walls.N,2)';
S = X*walls.E' - sum(walls.A.*walls.E,2)';
inside = false(size(H));
for w = 1:n
    [left, slopeL]  = side(reach(w).left, H(:,w));
    [right, slopeR] = side(reach(w).right, H(:,w));
    inside(:,w) = H(:,w)>=-tol & S(:,w)>=left-tol*(1+slopeL) & S(:,w)<=right+tol*(1+slopeR);
end
    function [s, slope] = side(chain, h)
        if size(chain,1)==1, s = chain(1,2); slope = 0; return, end
        s = interp1(chain(:,1),chain(:,2),min(max(h,0),chain(end,1)));
        slope = max(abs(diff(chain(:,2))./diff(chain(:,1))));
    end
end % Ends fcn_INTERNAL_wallHeights

%% fcn_INTERNAL_reachHeights
function R = fcn_INTERNAL_reachHeights(X, walls, reach, tol)
% Rule R6: the lowest of the walls that can reach the point
[H, inside] = fcn_INTERNAL_wallHeights(X, walls, reach, tol);
H(~inside) = inf;
R = min(H,[],2);
end % Ends fcn_INTERNAL_reachHeights

%% fcn_INTERNAL_pieceHeights
function R = fcn_INTERNAL_pieceHeights(X, walls, pieces, reach, rule, tol)
% Rules R1 to R5: in each piece holding the point, the lowest of the
% piece's own walls (whole lines) and of the others the rule allows
[H, inside] = fcn_INTERNAL_wallHeights(X, walls, reach, tol);
R = -inf(size(X,1),1);
for k = 1:numel(pieces)
    P = pieces(k).points; Q = P([2:end 1],:); D = (Q-P)./vecnorm(Q-P,2,2);
    leftOf = X*[-D(:,2) D(:,1)]' - sum(P.*[-D(:,2) D(:,1)],2)';
    here = all(leftOf>=-10*tol,2);
    if ~any(here), continue, end
    own = pieces(k).walls; G = H(here,:); allowed = false(size(G)); allowed(:,own) = true;
    others = unique(vertcat(zeros(0,1),pieces(pieces(k).neighbours).walls));
    switch rule
        case 'neighbourLines', allowed(:,others) = true;
        case 'neighbourReach', allowed(:,others) = allowed(:,others) | inside(here,others);
        case 'allReach',       allowed = allowed | inside(here,:);
    end
    G(~allowed) = inf;
    R(here) = max(R(here), min(G,[],2));
end
end % Ends fcn_INTERNAL_pieceHeights

%% fcn_INTERNAL_pieces
function pieces = fcn_INTERNAL_pieces(walls, tracks, tol)
% The pieces the cuts leave: walls and cuts split where they touch, then
% each region walked round with its inside on the left
Nw = size(walls.A,1);
starts = [walls.A; vertcat(zeros(0,2),tracks.p)]; ends = [walls.B; vertcat(zeros(0,2),tracks.q)];
nodes = zeros(0,2);
for p = [starts; ends]'
    if isempty(nodes) || min(vecnorm(nodes-p',2,2))>10*tol, nodes(end+1,:) = p'; end %#ok<AGROW>
end
half = zeros(0,3);                                  % from, to, label
for s = 1:size(starts,1)
    d = ends(s,:)-starts(s,:); len = norm(d); d = d/len;
    along = (nodes-starts(s,:))*d'; off = abs((nodes-starts(s,:))*[-d(2); d(1)]);
    on = find(off<20*tol & along>-20*tol & along<len+20*tol); [~,k] = sort(along(on)); on = on(k);
    here = [on(1:end-1) on(2:end) s*ones(numel(on)-1,1)];
    half = [half; here]; %#ok<AGROW>
    if s>Nw, half = [half; here(:,[2 1 3])]; end %#ok<AGROW>
end
[~,k] = unique(half(:,1:2),'rows','stable'); half = half(k,:);
direction = nodes(half(:,2),:)-nodes(half(:,1),:); angle = atan2(direction(:,2),direction(:,1));
n = size(half,1); next = zeros(n,1);
for h = 1:n
    out = find(half(:,1)==half(h,2)); turn = mod(angle(h)+pi-angle(out),2*pi);
    turn(half(out,2)==half(h,1)) = 2*pi;            % turn back only if nothing else leaves
    [~,k] = min(turn); next(h) = out(k);
end
pieces = struct('points',{},'walls',{},'neighbours',{},'isConvex',{},'area',{}); pieceOf = zeros(n,1); members = {};
for h = 1:n
    if pieceOf(h)>0, continue, end
    k = h; list = zeros(0,1);
    while pieceOf(k)==0, pieceOf(k) = numel(members)+1; list(end+1,1) = k; k = next(k); end %#ok<AGROW>
    members{end+1} = list; %#ok<AGROW>
end
for m = 1:numel(members)
    list = members{m}; P = nodes(half(list,1),:); Q = P([2:end 1],:); D = (Q-P)./vecnorm(Q-P,2,2); F = D([2:end 1],:);
    labels = half(list,3);
    back = arrayfun(@(k) find([half(:,1)==half(k,2) & half(:,2)==half(k,1); true],1), list(labels>Nw));
    around = pieceOf(back(back<=n));
    pieces(m).points = P; pieces(m).walls = unique(labels(labels<=Nw)); pieces(m).neighbours = setdiff(unique(around),m);
    pieces(m).isConvex = all(D(:,1).*F(:,2)-D(:,2).*F(:,1) > -1e-6);
    pieces(m).area = 0.5*sum(P(:,1).*Q(:,2)-Q(:,1).*P(:,2));
end
end % Ends fcn_INTERNAL_pieces

%% fcn_INTERNAL_library
function [corners, events, strips, lastArea] = fcn_INTERNAL_library(cuts, skeleton, shapeSize)
% From the library's skeleton, for the pieces that have area:
%   corners: [x y cut] of every corner at the start and end of each depth
%   events:  [x y cut] where corners meet, part, or change direction
%   strips:  what each wall sweeps in each depth
%   lastArea: the cut at which no area is left
corners = zeros(0,3); events = zeros(0,3); lastArea = 0;
strips = struct('a',{},'va',{},'b',{},'vb',{},'cut',{},'dt',{});
startNow = zeros(0,4); endBefore = zeros(0,4);      % x y and direction, corners that turn
for d = 1:numel(cuts)
    startNow = zeros(0,4); endNow = zeros(0,4);
    if d<numel(cuts), dt = cuts(d+1)-cuts(d); else, dt = 0; end
    for k = 1:numel(skeleton(d).polytope)
        P = skeleton(d).polytope(k);
        if isempty(P.Faces) || size(P.Vertices,1)<3 || dt<=0, continue, end
        V = P.vector_direction_of_unit_cut; middle = P.Vertices + V*dt/2; F = P.Faces;
        area = 0.5*sum(middle(F(:,1),1).*middle(F(:,2),2)-middle(F(:,2),1).*middle(F(:,1),2));
        if area<1e-13*shapeSize^2, continue, end
        lastArea = cuts(d+1);
        finish = P.Vertices + V*dt;
        corners = [corners; P.Vertices cuts(d)*ones(size(V,1),1); finish cuts(d+1)*ones(size(V,1),1)]; %#ok<AGROW>
        D = middle(F(:,2),:)-middle(F(:,1),:); D = D./vecnorm(D,2,2);
        straight = false(size(V,1),1);
        for v = 1:size(V,1)
            in = D(F(:,2)==v,:); out = D(F(:,1)==v,:);
            if size(in,1)==1 && size(out,1)==1, straight(v) = abs(cross2(in,out))<1e-9 && in*out'>0; end
        end
        startNow = [startNow; P.Vertices(~straight,:) V(~straight,:)]; %#ok<AGROW>
        endNow   = [endNow; finish(~straight,:) V(~straight,:)]; %#ok<AGROW>
        for f = 1:size(F,1)
            strips(end+1) = struct('a',P.Vertices(F(f,1),:),'va',V(F(f,1),:),'b',P.Vertices(F(f,2),:),'vb',V(F(f,2),:),'cut',cuts(d),'dt',dt); %#ok<AGROW>
        end
    end
    if d>1
        % A place is an event unless exactly one corner passes through it,
        % going on in the same direction
        places = [endBefore(:,1:2); startNow(:,1:2)]; used = false(size(places,1),1);
        for p = 1:size(places,1)
            if used(p), continue, end
            near = vecnorm(places-places(p,:),2,2)<1e-8*shapeSize; used(near) = true;
            before = endBefore(near(1:size(endBefore,1)),3:4); after = startNow(near(size(endBefore,1)+1:end),3:4);
            smooth = size(before,1)==1 && size(after,1)==1 && norm(before-after)<1e-6*(1+norm(before));
            if ~smooth, events(end+1,:) = [places(p,:) cuts(d)]; end %#ok<AGROW>
        end
    end
    endBefore = endNow;
end
end % Ends fcn_INTERNAL_library

%% fcn_INTERNAL_stripHeights
function R = fcn_INTERNAL_stripHeights(X, strips, tol)
% The cut at which the library's moving walls sweep each point
R = inf(size(X,1),1);
for k = 1:numel(strips)
    q = strips(k); e = q.b-q.a; e2 = e + (q.vb-q.va)*q.dt;
    if norm(e2)>norm(e), e = e2; end                 % a wall can start or end with no length
    if norm(e)==0, continue, end
    e = e/norm(e); N = [-e(2) e(1)];
    h = (X-q.a)*N'; s = (X-q.a)*e';
    in = h>=-tol & h<=q.dt+tol & s>=(q.va*e')*h-tol*(1+norm(q.va)) & s<=(q.b-q.a)*e'+(q.vb*e')*h+tol*(1+norm(q.vb));
    R(in) = min(R(in),q.cut+h(in));
end
end % Ends fcn_INTERNAL_stripHeights

%% fcn_INTERNAL_randomPoints
function X = fcn_INTERNAL_randomPoints(loops, n, seed)
% n points spread evenly inside the shape, the same for the same seed
stream = RandStream('mt19937ar','Seed',seed); joined = fcn_INTERNAL_join(loops);
low = min(joined); wide = max(joined)-low; X = zeros(0,2);
while size(X,1)<n
    Y = low + rand(stream,2*n,2).*wide; X = [X; Y(inpolygon(Y(:,1),Y(:,2),joined(:,1),joined(:,2)),:)]; %#ok<AGROW>
end
X = X(1:n,:);
end % Ends fcn_INTERNAL_randomPoints

%% fcn_INTERNAL_join
function joined = fcn_INTERNAL_join(loops)
% The loops one after another, with a NaN row between them
joined = zeros(0,2);
for k = 1:numel(loops), joined = [joined; loops{k}; nan nan]; end %#ok<AGROW>
joined = joined(1:end-1,:);
end % Ends fcn_INTERNAL_join

%% fcn_INTERNAL_events
function events = fcn_INTERNAL_events(walls, reach, loops, shapeSize)
% The skeleton's events from rule R6 alone, with no library skeleton: every
% point at the same distance from three walls, inside the shape, within
% reach of all three, and not swept earlier by any other wall
n = size(walls.A,1); T = nchoosek(1:n,3); c = sum(walls.A.*walls.N,2);
% Solve N*x - h = c for the three walls (Cramer's rule, all triples at once)
N1 = walls.N(T(:,1),:); d2 = walls.N(T(:,2),:)-N1; d3 = walls.N(T(:,3),:)-N1;
g2 = c(T(:,2))-c(T(:,1)); g3 = c(T(:,3))-c(T(:,1));
det3 = d2(:,1).*d3(:,2)-d2(:,2).*d3(:,1); ok = abs(det3)>1e-10;
X = [g2.*d3(:,2)-g3.*d2(:,2), d2(:,1).*g3-d3(:,1).*g2]./det3;
h = sum(X.*N1,2)-c(T(:,1));
joined = fcn_INTERNAL_join(loops); low = min(joined); high = max(joined);
ok = ok & h>1e-9*shapeSize & all(X>=low & X<=high,2);
X = X(ok,:); h = h(ok); T = T(ok,:); tol = 1e-9*shapeSize;
[H, inside] = fcn_INTERNAL_wallHeights(X, walls, reach, tol);
rows = (1:size(X,1))';
reached = inside(sub2ind(size(inside),rows,T(:,1))) & inside(sub2ind(size(inside),rows,T(:,2))) & inside(sub2ind(size(inside),rows,T(:,3)));
H(~inside) = inf;
front = reached & min(H,[],2)>=h-tol & inpolygon(X(:,1),X(:,2),joined(:,1),joined(:,2));
found = [X(front,:) h(front)]; events = zeros(0,3);
for k = 1:size(found,1)
    if isempty(events) || min(vecnorm(events-found(k,:),2,2))>1e-8*shapeSize, events(end+1,:) = found(k,:); end %#ok<AGROW>
end
end % Ends fcn_INTERNAL_events

%% fcn_INTERNAL_match
function [isAlone, place, time] = fcn_INTERNAL_match(first, second, tolPlace)
% For each event of the first list: how far the nearest of the second is
n = size(first,1); place = inf(n,1); time = inf(n,1);
if ~isempty(second)
    for k = 1:n
        [~,j] = min(vecnorm(second-first(k,:),2,2));
        place(k) = norm(second(j,1:2)-first(k,1:2)); time(k) = abs(second(j,3)-first(k,3));
    end
end
isAlone = place>tolPlace | time>tolPlace;
end % Ends fcn_INTERNAL_match

%% fcn_INTERNAL_outlineArea
function total = fcn_INTERNAL_outlineArea(outline)
% The area inside an outline: its loops' signed areas (a NaN row ends each)
total = 0; ends = [0; find(isnan(outline(:,1)))];
for k = 1:numel(ends)-1
    p = outline(ends(k)+1:ends(k+1)-1,:); p = p - p(1,:);
    total = total + 0.5*sum(p(1:end-1,1).*p(2:end,2) - p(2:end,1).*p(1:end-1,2));
end
end % Ends fcn_INTERNAL_outlineArea

%% fcn_INTERNAL_lines
function L = fcn_INTERNAL_lines(cuts, skeleton)
% The library's skeleton as line segments, for drawing
L = zeros(0,4);
for d = 1:numel(cuts)-1
    for k = 1:numel(skeleton(d).polytope)
        P = skeleton(d).polytope(k);
        if isempty(P.Faces), continue, end
        L = [L; P.Vertices P.Vertices+P.vector_direction_of_unit_cut*(cuts(d+1)-cuts(d))]; %#ok<AGROW>
    end
end
end % Ends fcn_INTERNAL_lines

%% fcn_INTERNAL_stack
function M = fcn_INTERNAL_stack(results, rule)
M = zeros(numel(results),2);
for k = 1:numel(results), M(k,:) = results(k).wrongShare(rule,:); end
end % Ends fcn_INTERNAL_stack

%% fcn_INTERNAL_figurePieces
function fcn_INTERNAL_figurePieces(results, file)
% Four shapes: the convex pieces, the cuts stopped in order of time, and
% the skeleton
fh = figure('Visible','off','Units','inches','Position',[1 1 6 4.6],'Name','Claude: W055 pieces');
tl = tiledlayout(fh,2,2,'TileSpacing','compact','Padding','compact');
for name = {'drawn horse','drawn pedestrian','showcase floor plan','showcase warehouse'}
    r = results(find(strcmp({results.name},name{1}),1));
    ah = nexttile(tl); hold(ah,'on'); axis(ah,'equal'); axis(ah,'off');
    colours = lines(numel(r.piecesTime));
    for k = 1:numel(r.piecesTime)
        P = r.piecesTime(k).points; fill(ah,P(:,1),P(:,2),colours(k,:),'FaceAlpha',0.3,'EdgeColor','none');
    end
    S = r.skeletonLines; plot(ah,S(:,[1 3])',S(:,[2 4])','-','Color',[0.45 0.45 0.45],'LineWidth',0.4);
    p = vertcat(r.tracksTime.p); q = vertcat(r.tracksTime.q);
    plot(ah,[p(:,1) q(:,1)]',[p(:,2) q(:,2)]','-','Color',[0.8 0 0],'LineWidth',1);
    for k = 1:numel(r.loops), plot(ah,r.loops{k}(:,1),r.loops{k}(:,2),'k-','LineWidth',0.8); end
    title(ah,sprintf('%s: %d pieces',name{1},r.Npieces),'FontSize',8,'FontWeight','normal','Interpreter','none');
end
title(tl,'Convex pieces (colours) from cuts stopped in order of time (red); skeleton (grey)','FontSize',9);
exportgraphics(fh,file,'Resolution',300); close(fh);
end % Ends fcn_INTERNAL_figurePieces

%% fcn_INTERNAL_figureErrors
function fcn_INTERNAL_figureErrors(results, file)
% The largest corner error of each rule, one dot per shape with inward corners
use = [results.Nreflex]>0; E = vertcat(results(use).cornerError); E = max(E(:,1:6),1e-17);
fh = figure('Visible','off','Units','inches','Position',[1 1 6 4],'Name','Claude: W055 errors');
ah = axes(fh); hold(ah,'on'); grid(ah,'on'); stream = RandStream('mt19937ar','Seed',1);
for k = 1:6
    plot(ah,k+0.5*(rand(stream,size(E,1),1)-0.5),E(:,k),'.','Color',[0 0.3 0.65],'MarkerSize',8);
end
plot(ah,[0.5 6.5],[1e-9 1e-9],'--','Color',[0.8 0 0],'LineWidth',1);
text(ah,0.55,4e-9,'agreement limit, 1e-9','FontSize',8,'Color',[0.8 0 0]);
set(ah,'YScale','log','XTick',1:6,'XTickLabel',{'R1','R2','R3','R4','R5','R6'}); xlim(ah,[0.5 6.5]); ylim(ah,[3e-18 3]);
ylabel(ah,'Largest height error at a skeleton corner / size','FontSize',9);
title(ah,sprintf('Each dot is one of %d shapes with inward corners',sum(use)),'FontSize',9,'FontWeight','normal');
exportgraphics(fh,file,'Resolution',300); close(fh);
end % Ends fcn_INTERNAL_figureErrors
