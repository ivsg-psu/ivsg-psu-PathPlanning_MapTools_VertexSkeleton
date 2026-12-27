% script_study_VSkel_localUpdate.m
% A research study of 2026-12-26 (card #4, W056; drafted with Claude): see
% Studies/README.md. Not on the path. Run from MATLAB with
% run('<repo>/Studies/script_study_VSkel_localUpdate.m').
% For a short trial (a few shapes), first: setenv('VSKEL_STUDY_QUICK','1')
studyRun_main();

function studyRun_main()
% After an edit to a shape, can its skeleton be updated from the old one
% with a small recomputation, and be exactly right? The method, the
% controls and what would show the idea wrong are in section 6 of
% Documents/Documentation_VertexSkeleton_research_locality.md.
%   Part A: edits of growing size on many shapes, against the library's full
%           recompute and the prototype's own, with a growing region and
%           with fixed regions of 0 to 3 rings, and the controls.
%   Part B: 20 edits one after another, each updated from the last update.
%   Part C: one edit of a fixed size on outlines of growing size.
%   Part D: exact shapes with no random shift, which the prototype may not manage.
% Writes localUpdate.txt and .mat to VSkel_Studies in the temporary folder,
% and figures to the repo's Images/.
isQuick = strcmp(getenv('VSKEL_STUDY_QUICK'),'1');
scratch = fullfile(tempdir,'VSkel_Studies');
if ~isfolder(scratch), mkdir(scratch); end
studyFolder = fileparts(mfilename('fullpath'));
repoRoot = fileparts(studyFolder);
oldPath = addpath(studyFolder, fullfile(repoRoot,'Functions'));
warningState = warning('off','all');
restore = onCleanup(@() fcn_INTERNAL_restore(oldPath, warningState)); %#ok<NASGU>
nameSuffix = ''; if isQuick, nameSuffix = '_quick'; end
fid = fopen(fullfile(scratch,['localUpdate' nameSuffix '.txt']),'w','n','UTF-8');
closeFile = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s start\n',char(datetime('now','Format','yyyy-MM-dd HH:mm')));
rng(56);

%% Part A
shapeList = fcn_INTERNAL_shapes(isQuick);
magnitudes = [0.01 0.03 0.1 0.3];
kinds = {'corner moved','wall moved','notch added','notch removed','hole moved'};
res = struct([]); Nskipped = 0; Ntried = 0; baseBad = {};
for s = 1:numel(shapeList)
    base = shapeList(s).shape;
    [okBase, ~, whyBase] = fcn_INTERNAL_checkAgainstLibrary(base);
    if ~okBase, baseBad{end+1} = [shapeList(s).name ': ' whyBase]; end %#ok<AGROW>
    for m = magnitudes
        for k = 1:numel(kinds)
            if k==5 && numel(base.Loops)<2, continue, end
            [before, after, edited, ok] = fcn_INTERNAL_edit(base, kinds{k}, m);
            if ~ok, Nskipped = Nskipped + 1; continue, end
            Ntried = Ntried + 1; useLibrary = numel([after.Loops{:}])<=30 || mod(Ntried,4)==0; % the library is slow on many walls
            r = fcn_INTERNAL_oneEdit(before, after, edited, useLibrary);
            r.shape = shapeList(s).name; r.family = shapeList(s).family; r.kind = kinds{k}; r.magnitude = m;
            r.before = before; r.after = after; r.edited = edited;
            res = [res r]; %#ok<AGROW>
        end
    end
    fprintf(fid,'%s  %-28s %3d walls, %d edits so far\n',char(datetime('now','Format','HH:mm:ss')), shapeList(s).name, numel([base.Loops{:}]), numel(res));
end
fprintf(fid,'\nPART A: %d edits on %d shapes; %d combinations skipped (no valid edit found)\n', numel(res), numel(shapeList), Nskipped);
fprintf(fid,'Unedited shapes where the prototype''s full run differs from the library: %d\n', numel(baseBad));
fprintf(fid,'    %s\n', baseBad{:});
fcn_INTERNAL_report(fid, res, kinds, magnitudes);

%% Part B: many edits in a row
fprintf(fid,'\nPART B: 20 edits (3%%) in a row, each updated from the last update\n');
chainNames = {'drawn horse','single bush','random bush 1','random star 1','random with holes 1','warehouse with perimeter pillars'};
if isQuick, chainNames = chainNames(1:2); end
chain = struct([]);
for c = 1:numel(chainNames)
    current = shapeList(strcmp({shapeList.name},chainNames{c}));
    if isempty(current), current = fcn_INTERNAL_shapes(false); current = current(strcmp({current.name},chainNames{c})); end
    shape = current.shape; run = fcn_VSkel_studyLocalUpdate(shape); Nsame = 0; Ndone = 0; work = [0 0];
    for q = 1:20
        [~, after, ~, ok] = fcn_INTERNAL_edit(shape, kinds{randi(3)}, 0.03);
        if ~ok, continue, end
        Ndone = Ndone + 1;
        run = fcn_VSkel_studyLocalUpdate(after, Old=run);
        full = fcn_VSkel_studyLocalUpdate(after);
        Nsame = Nsame + fcn_INTERNAL_sameRuns(run, full, after.Size);
        work = work + [run.Ntests+run.Ncollapse, full.Ntests+full.Ncollapse];
        shape = after;
    end
    [okLast, worstLast, why] = fcn_INTERNAL_checkAgainstLibrary(shape, run);
    chain = [chain struct('name',chainNames{c},'Ndone',Ndone,'Nsame',Nsame,'okLast',okLast,'work',work)]; %#ok<AGROW>
    fprintf(fid,'  %-34s %2d edits, %2d the same as a full run; the last against the library: %s (worst corner %.1e of the size) %s; work %.0f%% of full\n', ...
        chainNames{c}, Ndone, Nsame, fcn_INTERNAL_yes(okLast), worstLast, why, 100*work(1)/work(2));
end

%% Part C: the same edit on growing outlines
fprintf(fid,'\nPART C: one corner moved by a fixed distance, on outlines of growing size\n');
Nlist = [24 48 96 192 384]; repeats = 10;
if isQuick, Nlist = Nlist(1:3); repeats = 3; end
growth = struct([]);
for N = Nlist
    w = zeros(repeats,6);
    for q = 1:repeats
        shape = fcn_INTERNAL_wavyOutline(N);
        ok = false;
        while ~ok, [before, after, ~, ok] = fcn_INTERNAL_edit(shape, 'corner moved', 0.4/shape.Size); end
        old = fcn_VSkel_studyLocalUpdate(before);
        tic; full = fcn_VSkel_studyLocalUpdate(after); tFull = toc;
        tic; upd = fcn_VSkel_studyLocalUpdate(after, Old=old); tUpd = toc;
        w(q,:) = [upd.Ntests+upd.Ncollapse, full.Ntests+full.Ncollapse, upd.Nnew, full.Nnew, tUpd/tFull, fcn_INTERNAL_sameRuns(upd, full, after.Size)];
    end
    growth = [growth struct('N',N,'w',w)]; %#ok<AGROW>
    fprintf(fid,'  %3d corners: work %6.0f of %7.0f (median %.1f%%), events computed %5.1f of %5.1f, time ratio %.2f (median), same as full %d of %d\n', ...
        N, mean(w(:,1)), mean(w(:,2)), 100*median(w(:,1)./w(:,2)), mean(w(:,3)), mean(w(:,4)), median(w(:,5)), sum(w(:,6)), repeats);
end

%% Part D: exact shapes, whose events may fall together
% The named test shapes as they are, with no random shift: does the
% prototype's full run manage them at all?
[names, info] = fcn_VSkel_loadTestShape('list');
use = find(~startsWith(names(:),'random') & ~[info.IsCleanupCase]' & ~[info.BreaksDirectionRule]' & ~startsWith(names(:),'single') & ~startsWith(names(:),'drawn'))';
exact = {};
for k = use
    loops = fcn_VSkel_loadTestShape(names{k}); loops = cellfun(@(p) p(1:end-1,:), loops, 'UniformOutput',false);
    try
        [ok, ~, why] = fcn_INTERNAL_checkAgainstLibrary(fcn_INTERNAL_fromCorners(loops));
    catch ME
        ok = false; why = ME.identifier;
    end
    exact(end+1,:) = {names{k}, ok, why}; %#ok<AGROW>
end
fprintf(fid,'\nPART D: exact named shapes (no random shift): the prototype''s full run agrees with the library on %d of %d\n', nnz([exact{:,2}]), size(exact,1));
for k = 1:size(exact,1), if ~exact{k,2}, fprintf(fid,'    %s: %s\n', exact{k,1}, exact{k,3}); end, end

save(fullfile(scratch,['localUpdate' nameSuffix '.mat']),'res','chain','growth','baseBad','Nskipped','exact');
if ~isQuick, fcn_INTERNAL_figures(res, growth, fullfile(repoRoot,'Images')); end
fprintf(fid,'%s done\n',char(datetime('now','Format','yyyy-MM-dd HH:mm')));
end % Ends studyRun_main

%% Functions follow

%% fcn_INTERNAL_restore
function fcn_INTERNAL_restore(oldPath, warningState)
path(oldPath); warning(warningState);
end % Ends fcn_INTERNAL_restore

%% fcn_INTERNAL_yes
function text = fcn_INTERNAL_yes(flag)
if flag, text = 'right'; else, text = 'WRONG'; end
end % Ends fcn_INTERNAL_yes

%% fcn_INTERNAL_shapes
function list = fcn_INTERNAL_shapes(isQuick)
% EDIT HERE: the shapes, as {name in fcn_VSkel_loadTestShape, seeds, family}
entries = {
    'drawn pedestrian', 0, 'drawn'; 'drawn horse', 0, 'drawn'; 'drawn tree', 0, 'drawn'; ...
    'drawn cyclist', 0, 'drawn'; 'drawn dog', 0, 'drawn'; 'single bush', 0, 'drawn'; ...
    'random star', 1:6, 'star'; 'random bush', 1:6, 'bush'; 'random convex', 1:6, 'convex'; ...
    'random right-angled', 1:8, 'near right-angled'; 'random with holes', 1:8, 'holes'; ...
    'warehouse with perimeter pillars', 0, 'holes'};
if isQuick
    entries = {'drawn horse',0,'drawn';'single bush',0,'drawn';'random star',1:2,'star'; ...
        'random right-angled',1:3,'near right-angled';'random with holes',1:3,'holes';'random convex',1,'convex'};
end
list = struct('name',{},'family',{},'shape',{});
for e = 1:size(entries,1)
    for seed = entries{e,2}
        if seed==0
            loops = fcn_VSkel_loadTestShape(entries{e,1}); name = entries{e,1};
        else
            loops = fcn_VSkel_loadTestShape(entries{e,1}, Seed=seed); name = sprintf('%s %d',entries{e,1},seed);
        end
        all = vertcat(loops{:}); sizeShape = max(range(all,1));
        jitter = RandStream('mt19937ar','Seed',1000+seed);
        amount = 0.001; % halved until the outline does not cross itself (the bush has corners 1.4 mm apart)
        ok = false;
        while ~ok
            moved = cellfun(@(p) p(1:end-1,:) + amount*sizeShape*(2*rand(jitter,size(p,1)-1,2)-1), loops, 'UniformOutput',false);
            shape = fcn_INTERNAL_fromCorners(moved); ok = fcn_INTERNAL_isValid(shape); amount = amount/2;
        end
        list(end+1) = struct('name',name,'family',entries{e,3},'shape',shape); %#ok<AGROW>
    end
end
end % Ends fcn_INTERNAL_shapes

%% fcn_INTERNAL_fromCorners
function shape = fcn_INTERNAL_fromCorners(loops)
% Open corner loops (inside on the left) to walls. Line k runs from corner
% k-1 to corner k, so that corner k is where line k meets line k+1
shape.Lines = zeros(0,3); shape.Loops = cell(1,numel(loops));
for q = 1:numel(loops)
    P = loops{q}; n = size(P,1); first = size(shape.Lines,1);
    shape.Lines = [shape.Lines; fcn_INTERNAL_lineThrough(P([n 1:n-1],:), P)];
    shape.Loops{q} = first + (1:n);
end
shape.Size = max(range(vertcat(loops{:}),1));
end % Ends fcn_INTERNAL_fromCorners

%% fcn_INTERNAL_lineThrough
function L = fcn_INTERNAL_lineThrough(a, b)
d = (b-a)./vecnorm(b-a,2,2); n = [-d(:,2) d(:,1)];
L = [n sum(n.*a,2)];
end % Ends fcn_INTERNAL_lineThrough

%% fcn_INTERNAL_corners
function loops = fcn_INTERNAL_corners(shape)
loops = cell(size(shape.Loops));
for q = 1:numel(loops)
    ids = shape.Loops{q}; n = numel(ids); P = zeros(n,2);
    for k = 1:n
        L = shape.Lines(ids([k mod(k,n)+1]),:); P(k,:) = (L(:,1:2)\L(:,3))';
    end
    loops{q} = P;
end
end % Ends fcn_INTERNAL_corners

%% fcn_INTERNAL_isValid
function ok = fcn_INTERNAL_isValid(shape)
% Every wall still runs its own way, no loop crosses or touches itself or
% another, and the holes are inside
loops = fcn_INTERNAL_corners(shape); ok = false; signedArea = 0;
for q = 1:numel(loops)
    P = loops{q}; n = size(P,1); step = P - P([n 1:n-1],:); L = shape.Lines(shape.Loops{q},:);
    if any(~isfinite(P(:))) || any(sum(step.*[L(:,2) -L(:,1)],2) < 1e-4*shape.Size), return, end
    signedArea = signedArea + 0.5*sum(P(:,1).*P([2:n 1],2) - P([2:n 1],1).*P(:,2));
end
X = cellfun(@(p) p(:,1), loops,'UniformOutput',false); Y = cellfun(@(p) p(:,2), loops,'UniformOutput',false);
ps = polyshape(X, Y);
ok = ps.NumRegions==1 && ps.NumHoles==numel(loops)-1 && abs(area(ps)-signedArea) < 1e-9*shape.Size^2 ...
    && size(rmmissing(ps.Vertices),1)==sum(cellfun(@(p) size(p,1),loops));
end % Ends fcn_INTERNAL_isValid

%% fcn_INTERNAL_edit
function [before, after, edited, ok] = fcn_INTERNAL_edit(shape, kind, magnitude)
% One random edit. edited: the lines of the shape before the edit whose
% walls the edit touched
ok = false; before = shape; after = shape; edited = [];
distance = magnitude*shape.Size;
for attempt = 1:60
    after = shape; N = size(shape.Lines,1);
    q = randi(numel(shape.Loops)); loop = shape.Loops{q}; n = numel(loop); k = randi(n);
    switch kind
        case 'corner moved'
            P = fcn_INTERNAL_corners(shape); P = P{q};
            p = P(k,:) + distance*fcn_INTERNAL_direction(); next = mod(k,n)+1;
            after.Lines = [shape.Lines; fcn_INTERNAL_lineThrough(P(mod(k-2,n)+1,:), p); fcn_INTERNAL_lineThrough(p, P(next,:))];
            after.Loops{q}([k next]) = N + [1 2]; edited = loop([k next]);
        case 'wall moved'
            after.Lines = [shape.Lines; shape.Lines(loop(k),:) + [0 0 sign(rand-0.5)*distance]];
            after.Loops{q}(k) = N+1; edited = loop(k);
        case {'notch added','notch removed'}
            P = fcn_INTERNAL_corners(shape); P = P{q};
            a = P(mod(k-2,n)+1,:); b = P(k,:); len = norm(b-a); d = (b-a)/len; in = [-d(2) d(1)];
            if len<1.3*distance, continue, end
            from = (len-distance)*(0.1+0.8*rand); depth = sign(rand-0.5)*distance*(0.5+rand);
            q1 = a + from*d; q2 = q1 + distance*d;
            if rand<0.5 % a pointed notch
                mid = q1 + (0.3+0.4*rand)*distance*d + depth*in;
            else        % a four-sided one, not quite square
                mid = [q1 + 0.1*rand*distance*d + depth*in; q2 - 0.1*rand*distance*d + depth*(0.9+0.2*rand)*in];
            end
            chainPoints = [q1; mid; q2];
            after.Lines = [shape.Lines; fcn_INTERNAL_lineThrough(chainPoints(1:end-1,:), chainPoints(2:end,:))];
            newLines = N + (1:size(chainPoints,1)-1);
            after.Loops{q} = [loop(1:k) newLines loop(k) loop(k+1:end)]; edited = loop(k);
        case 'hole moved'
            q = 1 + randi(numel(shape.Loops)-1); loop = shape.Loops{q};
            shift = distance*fcn_INTERNAL_direction();
            moved = shape.Lines(loop,:); moved(:,3) = moved(:,3) + moved(:,1:2)*shift';
            after.Lines = [shape.Lines; moved]; after.Loops{q} = N + (1:numel(loop)); edited = loop;
    end
    if fcn_INTERNAL_isValid(after), ok = true; break, end
end
if ok && strcmp(kind,'notch removed')
    before = after; after = shape; after.Lines = before.Lines; edited = [edited newLines];
end
end % Ends fcn_INTERNAL_edit

%% fcn_INTERNAL_direction
function d = fcn_INTERNAL_direction()
a = 2*pi*rand; d = [cos(a) sin(a)];
end % Ends fcn_INTERNAL_direction

%% fcn_INTERNAL_oneEdit
function r = fcn_INTERNAL_oneEdit(before, after, edited, useLibrary)
% Everything measured for one edit
sizeShape = after.Size;
old = fcn_VSkel_studyLocalUpdate(before);
[full, tFull] = fcn_INTERNAL_timed(@() fcn_VSkel_studyLocalUpdate(after));
[upd, tUpd]   = fcn_INTERNAL_timed(@() fcn_VSkel_studyLocalUpdate(after, Old=old));
r.useLibrary = useLibrary; cuts = []; skel = 'not run'; tLibrary = NaN;
if useLibrary, [cuts, skel, tLibrary] = fcn_INTERNAL_library(after); end
r.Nwalls = numel([after.Loops{:}]);
[r.fullIsLibrary, r.worstFull, r.whyFull]     = fcn_INTERNAL_compareLibrary(full, cuts, skel, sizeShape);
[r.updateIsLibrary, r.worstUpdate, r.whyUpdate] = fcn_INTERNAL_compareLibrary(upd, cuts, skel, sizeShape);
[r.updateIsFull, r.worstSame] = fcn_INTERNAL_sameRuns(upd, full, sizeShape);
r.testsFull = full.Ntests; r.testsUpdate = upd.Ntests;
r.collapsesFull = full.Ncollapse; r.collapsesUpdate = upd.Ncollapse;
r.eventsFull = full.Nnew; r.eventsNew = upd.Nnew; r.eventsKept = upd.Nkept; r.rejoined = upd.Nrejoined;
r.timeFull = tFull; r.timeUpdate = tUpd; r.timeLibrary = tLibrary;
r.workRatio = (upd.Ntests+upd.Ncollapse)/(full.Ntests+full.Ncollapse);

% How much changed, and how many rings of faces it reached
[ring, Nlines] = fcn_INTERNAL_rings(old, edited, size(after.Lines,1), sizeShape);
[r.changedShare, r.ringsNeeded] = fcn_INTERNAL_change(old, full, ring, sizeShape);

% Fixed regions of 0 to 3 rings
isNew = true(Nlines,1); isNew([before.Loops{:}]) = false;
for k = 0:3
    f = struct('right',false,'spread',true,'finished',false,'crossing',false,'tooHigh',false,'stopped',true,'workRatio',NaN);
    try
        fixed = fcn_VSkel_studyLocalUpdate(after, Old=old, Allowed=(ring<=k | isNew));
        f.stopped = false; f.spread = fixed.Spread; f.finished = fixed.Finished;
        f.right = fixed.Finished && fcn_INTERNAL_sameRuns(fixed, full, sizeShape);
        [f.crossing, f.tooHigh] = fcn_INTERNAL_checks(fixed, after);
        f.workRatio = (fixed.Ntests+fixed.Ncollapse)/(full.Ntests+full.Ncollapse);
    catch
    end
    r.fixed(k+1) = f;
end
[r.falseCrossing, r.falseTooHigh] = fcn_INTERNAL_checks(full, after); % on a right answer: no alarm wanted

% Controls: both must be "different"
r.controlIgnoredEdit = fcn_INTERNAL_sameRuns(old, full, sizeShape) || fcn_INTERNAL_compareLibrary(old, cuts, skel, sizeShape);
nudged = full; longest = full.Arcs(:,4)-full.Arcs(:,3); [~, j] = max(longest);
nudged.P0(j,:) = nudged.P0(j,:) + 1e-5*sizeShape*[1 0];
r.controlNudged = fcn_INTERNAL_compareLibrary(nudged, cuts, skel, sizeShape);
end % Ends fcn_INTERNAL_oneEdit

%% fcn_INTERNAL_timed
function [run, t] = fcn_INTERNAL_timed(fcn)
times = zeros(1,3);
for k = 1:3, tic; run = fcn(); times(k) = toc; end
t = median(times);
end % Ends fcn_INTERNAL_timed

%% fcn_INTERNAL_library
function [cuts, skel, t] = fcn_INTERNAL_library(shape)
loops = fcn_INTERNAL_corners(shape); loops = cellfun(@(p) p([1:end 1],:), loops,'UniformOutput',false);
tic;
try
    [cuts, skel] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
catch ME
    cuts = []; skel = ME.identifier;
end
t = toc;
end % Ends fcn_INTERNAL_library

%% fcn_INTERNAL_checkAgainstLibrary
function [ok, worst, why] = fcn_INTERNAL_checkAgainstLibrary(shape, run)
if nargin<2, run = fcn_VSkel_studyLocalUpdate(shape); end
[cuts, skel] = fcn_INTERNAL_library(shape);
[ok, worst, why] = fcn_INTERNAL_compareLibrary(run, cuts, skel, shape.Size);
end % Ends fcn_INTERNAL_checkAgainstLibrary

%% fcn_INTERNAL_compareLibrary
function [ok, worst, why] = fcn_INTERNAL_compareLibrary(run, cuts, skel, sizeShape)
% The corners of every stage of the library's skeleton, at a third and two
% thirds of it, against the prototype's; and every event time. Library
% pieces that are only a line or a point, and its corners in the middle of
% a straight wall, have no counterpart in the prototype and are left out.
% worst: the largest distance between matching corners, over the size
tol = 1e-6; worst = 0; ok = false; why = '';
if isempty(cuts), why = ['library stopped: ' skel]; worst = NaN; return, end
if ~run.Finished, why = 'prototype did not finish'; worst = NaN; return, end
for d = 1:numel(cuts)-1
    dt = cuts(d+1)-cuts(d);
    if dt<1e-7*sizeShape, continue, end
    for f = [1/3 2/3]
        theirs = zeros(0,2);
        for p = 1:numel(skel(d).polytope)
            S = skel(d).polytope(p); n = size(S.Vertices,1);
            if n<3, continue, end
            X = S.Vertices + S.vector_direction_of_unit_cut*f*dt;
            before = zeros(n,1); after = before; before(S.Faces(:,2)) = S.Faces(:,1); after(S.Faces(:,1)) = S.Faces(:,2);
            % straight on: judged on the walls at the start of the stage
            % where they have a length, else on the moved ones
            u = X - X(before,:); w = X(after,:) - X; u = u./vecnorm(u,2,2); w = w./vecnorm(w,2,2);
            straight = abs(u(:,1).*w(:,2)-u(:,2).*w(:,1))<1e-7 & sum(u.*w,2)>0;
            theirs = [theirs; X(~straight,:)]; %#ok<AGROW>
        end
        t = cuts(d) + f*dt;
        on = run.Arcs(:,3)<t & run.Arcs(:,4)>t;
        mine = run.P0(on,:) + run.V(on,:)*t;
        if size(mine,1)~=size(theirs,1)
            why = sprintf('%d corners, library %d, at cut %.6g of %.6g', size(mine,1), size(theirs,1), t, cuts(end)); worst = Inf; return
        end
        if isempty(mine), continue, end
        D = hypot(mine(:,1)-theirs(:,1)', mine(:,2)-theirs(:,2)')/sizeShape;
        worst = max([worst; min(D,[],1)'; min(D,[],2)]);
    end
end
if worst>tol, why = sprintf('corners up to %.1e of the size apart', worst); return, end
times = run.Arcs(:,4);
late = max(min(abs(times - cuts(:)'),[],2))/sizeShape;
if late>tol, why = sprintf('event times up to %.1e of the size apart', late); return, end
ok = true;
end % Ends fcn_INTERNAL_compareLibrary

%% fcn_INTERNAL_sameRuns
function [same, worst] = fcn_INTERNAL_sameRuns(a, b, sizeShape)
% The same list of corner paths (both ways round), to 1e-9 of the size.
% Paths that last less than 1e-8 of the size are matched only if they can be
tol = 1e-9*sizeShape; worst = 0; same = a.Finished && b.Finished;
pairs = {a.Arcs, b.Arcs; b.Arcs, a.Arcs};
for way = 1:2
    X = pairs{way,1}; Y = pairs{way,2}; X = X(X(:,4)-X(:,3)>10*tol,:);
    for k = 1:size(X,1)
        rows = Y(:,1)==X(k,1) & Y(:,2)==X(k,2);
        gap = min([max(abs(Y(rows,3:4)-X(k,3:4)),[],2); Inf]);
        if ~(gap<=tol), same = false; return, end
        worst = max(worst, gap/sizeShape);
    end
end
end % Ends fcn_INTERNAL_sameRuns

%% fcn_INTERNAL_rings
function [ring, Nlines] = fcn_INTERNAL_rings(old, edited, Nlines, sizeShape)
% Ring 0: the edited walls; each next ring: walls whose faces share a path
arcs = old.Arcs(old.Arcs(:,4)-old.Arcs(:,3)>1e-9*sizeShape,1:2);
ring = inf(Nlines,1); ring(edited) = 0;
for k = 1:Nlines
    touching = [arcs(ring(arcs(:,1))==k-1,2); arcs(ring(arcs(:,2))==k-1,1)];
    touching = touching(isinf(ring(touching)));
    if isempty(touching), break, end
    ring(touching) = k;
end
end % Ends fcn_INTERNAL_rings

%% fcn_INTERNAL_change
function [share, rings] = fcn_INTERNAL_change(old, new, ring, sizeShape)
% The length of path in only one of the two skeletons, over the length of
% both; and the outermost ring with a changed path on it
runs = {old, new; new, old}; changed = 0; total = 0; rings = 0;
for way = 1:2
    X = runs{way,1}; Y = runs{way,2};
    speed = vecnorm(X.V,2,2);
    for k = 1:size(X.Arcs,1)
        a = X.Arcs(k,:); rows = Y.Arcs(:,1)==a(1) & Y.Arcs(:,2)==a(2);
        shared = sum(max(0, min(Y.Arcs(rows,4),a(4)) - max(Y.Arcs(rows,3),a(3))));
        L = speed(k)*(a(4)-a(3)); D = L - speed(k)*shared;
        total = total + L;
        if D>1e-7*sizeShape
            changed = changed + D; r = ring(a(1:2)); rings = max([rings; r(isfinite(r))]);
        end
    end
end
share = changed/total;
end % Ends fcn_INTERNAL_change

%% fcn_INTERNAL_checks
function [crossing, tooHigh] = fcn_INTERNAL_checks(run, shape)
% Two checks that need no right answer to compare with: no two paths cross,
% and no path is at a cut greater than its distance to the outline
S = shape.Size; T = run.Arcs(:,3:4); T(isnan(T)) = 0;
p = run.P0 + run.V.*T(:,1); q = run.P0 + run.V.*T(:,2);
keep = vecnorm(q-p,2,2)>1e-7*S; pk = p(keep,:); d = q(keep,:)-pk;
side = @(o,e,x) (e(:,1).*(x(:,2)'-o(:,2)) - e(:,2).*(x(:,1)'-o(:,1)))./vecnorm(e,2,2);
s1 = side(pk,d,pk); s2 = side(pk,d,pk+d); tol = 1e-7*S;
splits = (s1>tol & s2<-tol) | (s1<-tol & s2>tol);
crossing = any(splits & splits','all');
loops = fcn_INTERNAL_corners(shape); gap = inf(size(p,1),2);
for c = 1:numel(loops)
    P = loops{c}; n = size(P,1);
    for k = 1:n
        a = P(k,:); e = P(mod(k,n)+1,:)-a;
        for w = 1:2
            if w==1, x = p; else, x = q; end
            u = min(1,max(0,(x-a)*e'/(e*e'))); gap(:,w) = min(gap(:,w), vecnorm(x-a-u*e,2,2));
        end
    end
end
tooHigh = any(T > gap + 1e-7*S,'all');
end % Ends fcn_INTERNAL_checks

%% fcn_INTERNAL_wavyOutline
function shape = fcn_INTERNAL_wavyOutline(N)
% A closed outline of N corners whose bumps keep the same size as N grows:
% one bump per 8 corners, about 1 deep, corners about 0.6 apart
ok = false;
while ~ok
    angles = 2*pi*((1:N)' + 0.3*(rand(N,1)-0.5))/N; radius = 0.6*N/(2*pi) + 1;
    bump = repelem(0.5+rand(N/8,1),8).*sin(pi*(mod((0:N-1)',8)+0.5)/8).^2 + 0.2*rand(N,1);
    shape = fcn_INTERNAL_fromCorners({(radius+bump).*[cos(angles) sin(angles)]});
    ok = fcn_INTERNAL_isValid(shape);
end
end % Ends fcn_INTERNAL_wavyOutline

%% fcn_INTERNAL_report
function fcn_INTERNAL_report(fid, res, kinds, magnitudes)
line = @(name, r) fprintf(fid,'  %-26s %4d edits | update = library %4d of %4d, = own full %4d | full = library %4d of %4d | changed %5.1f%% (max %5.1f%%) | work %5.1f%% (90th pct %5.1f%%, max %6.1f%%) | events computed %5.1f%% | time %4.2f | rings median %g, 90th pct %g, max %g\n', ...
    name, numel(r), nnz([r.updateIsLibrary]), nnz([r.useLibrary]), nnz([r.updateIsFull]), nnz([r.fullIsLibrary]), nnz([r.useLibrary]), 100*median([r.changedShare]), 100*max([r.changedShare]), ...
    100*median([r.workRatio]), 100*fcn_INTERNAL_percentile([r.workRatio],90), 100*max([r.workRatio]), 100*median([r.eventsNew]./[r.eventsFull]), median([r.timeUpdate]./[r.timeFull]), ...
    median([r.ringsNeeded]), fcn_INTERNAL_percentile([r.ringsNeeded],90), max([r.ringsNeeded]));
fprintf(fid,'\nGrowing region (medians unless said)\n');
line('all', res);
for k = 1:numel(kinds), r = res(strcmp({res.kind},kinds{k})); if ~isempty(r), line(kinds{k}, r); end, end
for m = magnitudes, r = res([res.magnitude]==m); line(sprintf('size of edit %g%%',100*m), r); end
families = unique({res.family},'stable');
for k = 1:numel(families), line(families{k}, res(strcmp({res.family},families{k}))); end
fprintf(fid,'  worst corner, update against library: %.1e of the size; update against own full: %.1e\n', ...
    max([res([res.useLibrary]).worstUpdate]), max([res([res.updateIsFull]).worstSame]));
fprintf(fid,'  edits needing more than half the work: %d; more than all of it: %d\n', nnz([res.workRatio]>0.5), nnz([res.workRatio]>1));
fprintf(fid,'  of edits of 3%% or less: median work %.1f%%, more than half: %d of %d\n', 100*median([res([res.magnitude]<=0.03).workRatio]), ...
    nnz([res([res.magnitude]<=0.03).workRatio]>0.5), nnz([res.magnitude]<=0.03));
for edge = [0 0.1 0.2 0.3 0.4 0.5 0.6 0.8; 0.1 0.2 0.3 0.4 0.5 0.6 0.8 1]
    r = res([res.changedShare]>=edge(1) & [res.changedShare]<edge(2)+(edge(2)==1));
    if ~isempty(r), fprintf(fid,'  changed %3.0f-%3.0f%%: %4d edits, work median %5.1f%%, max %5.1f%%\n',100*edge, numel(r), 100*median([r.workRatio]), 100*max([r.workRatio])); end
end
fprintf(fid,'  library time over the prototype''s own full time, median %.1f\n', median([res.timeLibrary]./[res.timeFull],'omitnan'));

fprintf(fid,'\nFixed regions (section 4''s plan). "enough" = right, and nothing between walls outside the region changed\n');
needed = [res.ringsNeeded];
for k = 0:3
    f = arrayfun(@(r) r.fixed(k+1), res); right = [f.right];
    alarm = [f.spread] | ~[f.finished] | [f.stopped];
    fprintf(fid,'  ring %d: enough %4d of %4d (%4.1f%%) | alarm at the edge %4d (of them, changed paths really reach further: %d; right only because the change was let out: %d) | wrong %4d | wrong with no alarm %d | of the wrong ones: paths cross %d, cut above distance %d, neither %d | work %.1f%%\n', ...
        k, nnz(right&~alarm), numel(right), 100*mean(right&~alarm), nnz(alarm), nnz(alarm&needed>k), nnz(alarm&right), nnz(~right), nnz(~right&~alarm), ...
        nnz(~right&[f.crossing]), nnz(~right&[f.tooHigh]), nnz(~right&~[f.crossing]&~[f.tooHigh]), 100*median([f.workRatio],'omitnan'));
    for m = magnitudes
        s = [res.magnitude]==m;
        fprintf(fid,'      edits of %4.0f%%: enough %4d of %4d (%4.1f%%); wrong with no alarm %d\n', 100*m, nnz(right&~alarm&s), nnz(s), 100*nnz(right&~alarm&s)/nnz(s), nnz(~right&~alarm&s));
    end
end
fprintf(fid,'  the two other checks on right answers (alarms are false): paths cross %d, cut above distance %d\n', nnz([res.falseCrossing]), nnz([res.falseTooHigh]));

fprintf(fid,'\nControls (called "the same" although different; must be 0): edit ignored %d of %d, corner moved by 1e-5 %d of %d (library runs)\n', ...
    nnz([res.controlIgnoredEdit]), numel(res), nnz([res.controlNudged]), nnz([res.useLibrary]));

bad = find((~[res.updateIsLibrary] & [res.useLibrary]) | ~[res.updateIsFull]);
fprintf(fid,'\nEvery edit where the update is not both the library''s and the own full skeleton: %d\n', numel(bad));
for k = bad
    r = res(k);
    fprintf(fid,'  #%d %s, %s %g%%: full=library %d (%s), update=library %d (%s), update=full %d\n', k, r.shape, r.kind, 100*r.magnitude, r.fullIsLibrary, r.whyFull, r.updateIsLibrary, r.whyUpdate, r.updateIsFull);
end
end % Ends fcn_INTERNAL_report

%% fcn_INTERNAL_percentile
function p = fcn_INTERNAL_percentile(x, percent)
x = sort(x); p = x(max(1,ceil(percent/100*numel(x))));
end % Ends fcn_INTERNAL_percentile

%% fcn_INTERNAL_figures
function fcn_INTERNAL_figures(res, growth, imageFolder)
blue = [37 125 224]/255; orange = [244 114 48]/255; gray = [0.6 0.6 0.6]; ink = [0.2 0.2 0.2];
% Four edits: what the update kept and what it computed
want = {'drawn horse','corner moved',0.03; 'drawn tree','notch added',0.1; 'warehouse with perimeter pillars','hole moved',0.03; 'random bush 1','wall moved',0.03};
fh = figure('Visible','off','Units','inches','Position',[1 1 6 5],'Name','Claude: local update, examples');
tl = tiledlayout(fh,2,2,'TileSpacing','compact','Padding','compact');
for k = 1:4
    r = res(find(strcmp({res.shape},want{k,1}) & strcmp({res.kind},want{k,2}) & [res.magnitude]==want{k,3},1));
    ah = nexttile(tl); if isempty(r), continue, end
    hold(ah,'on'); axis(ah,'equal'); axis(ah,'off');
    old = fcn_VSkel_studyLocalUpdate(r.before); new = fcn_VSkel_studyLocalUpdate(r.after);
    T = new.Arcs(:,3:4); p = new.P0 + new.V.*T(:,1); q = new.P0 + new.V.*T(:,2); isKept = false(size(T,1),1);
    for j = 1:size(T,1)
        rows = old.Arcs(:,1)==new.Arcs(j,1) & old.Arcs(:,2)==new.Arcs(j,2);
        isKept(j) = any(max(abs(old.Arcs(rows,3:4)-T(j,:)),[],2) < 1e-7*r.after.Size);
    end
    h1 = plot(ah, [p(isKept,1) q(isKept,1)]', [p(isKept,2) q(isKept,2)]', '-', 'Color',gray, 'LineWidth',0.8);
    h2 = plot(ah, [p(~isKept,1) q(~isKept,1)]', [p(~isKept,2) q(~isKept,2)]', '-', 'Color',orange, 'LineWidth',1.4);
    for P = fcn_INTERNAL_corners(r.before), h3 = plot(ah, P{1}([1:end 1],1), P{1}([1:end 1],2), ':', 'Color',blue, 'LineWidth',1.2); end
    for P = fcn_INTERNAL_corners(r.after),  h4 = plot(ah, P{1}([1:end 1],1), P{1}([1:end 1],2), '-', 'Color',ink, 'LineWidth',0.8); end
    title(ah, sprintf('%s: %s %g%%\n%.0f%% of paths'' length changed', strrep(want{k,1},' with perimeter pillars',''), want{k,2}, 100*want{k,3}, 100*r.changedShare), 'FontSize',8, 'FontWeight','normal');
    if k==1, lg = legend(ah, [h1(1) h2(1) h3(1) h4(1)], {'path unchanged','path changed','outline before','outline after'}, 'Orientation','horizontal', 'FontSize',8, 'Box','off'); lg.Layout.Tile = 'south'; end
end
exportgraphics(fh, fullfile(imageFolder,'VSkel_research_localUpdate_examples.png'), 'Resolution',300); close(fh);
% The work: against the share that changed, and against the outline's size
fh = figure('Visible','off','Units','inches','Position',[1 1 6 4],'Name','Claude: local update, work');
tl = tiledlayout(fh,1,2,'TileSpacing','compact','Padding','compact');
ah = nexttile(tl); hold(ah,'on'); grid(ah,'on');
scatter(ah, 100*[res.changedShare], 100*[res.workRatio], 14, blue, 'filled', 'MarkerFaceAlpha',0.45);
plot(ah, [0 100],[50 50],'--','Color',ink,'LineWidth',0.8); text(ah, 98, 47, 'half of a full recompute','FontSize',7,'HorizontalAlignment','right','Color',ink);
xlabel(ah,'skeleton changed by the edit (% of length)'); ylabel(ah,'work of the update (% of full)'); xlim(ah,[0 100]); ylim(ah,[0 110]);
title(ah, sprintf('%d edits',numel(res)), 'FontWeight','normal'); ah.FontSize = 8;
ah = nexttile(tl); N = [growth.N]; full = arrayfun(@(g) mean(g.w(:,2)),growth); upd = arrayfun(@(g) mean(g.w(:,1)),growth);
loglog(ah, N, full, '-s','Color',orange,'MarkerFaceColor',orange,'LineWidth',1.5); hold(ah,'on'); grid(ah,'on');
loglog(ah, N, upd, '-o','Color',blue,'MarkerFaceColor',blue,'LineWidth',1.5);
xlabel(ah,'corners of the outline'); ylabel(ah,'tests and times computed (mean)'); xticks(ah,N); xlim(ah,[20 460]);
legend(ah, {'full recompute','update'}, 'Location','northwest','Box','off','FontSize',8);
title(ah,'one corner moved the same distance','FontWeight','normal'); ah.FontSize = 8;
exportgraphics(fh, fullfile(imageFolder,'VSkel_research_localUpdate_work.png'), 'Resolution',300); close(fh);
end % Ends fcn_INTERNAL_figures
