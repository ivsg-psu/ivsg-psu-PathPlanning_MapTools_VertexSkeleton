function run = fcn_VSkel_studyLocalUpdate(shape, options)
% fcn_VSkel_studyLocalUpdate
% Research helper (card #4, W056, 2026-12-26, drafted with Claude): the
% vertex skeleton of a shape from a small event simulator, either computed
% in full, or updated from the skeleton of the shape before an edit. Not
% part of the library and never on the path; see Studies/README.md and
% Documents/Documentation_VertexSkeleton_research_locality.md, section 6.
%
% FORMAT:
%
%      run = fcn_VSkel_studyLocalUpdate(shape, (Old=run), (Allowed=lines))
%
% INPUTS:
%
%      shape: a structure with
%         Lines - one row per wall line, [nx ny d]: the unit normal pointing
%                 into the shape, and its offset, so that the wall's front at
%                 cut t is the line nx*x + ny*y = d + t
%         Loops - a cell array; each loop is a row of line numbers in order
%                 (the inside on the left). Corner k is where line k meets
%                 line k+1. Two walls on one line may share its number.
%         Size  - the largest extent of the shape (sets the tolerances)
%      A line that an edit does not change must keep its number; a changed or
%      new line must get a new one.
%
%      (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      Old: the output of an earlier call, for the shape before the edit.
%      Empty (the default) computes everything.
%
%      Allowed: a logical vector, one entry per line: the walls a FIXED
%      region may recompute. Empty (the default) lets the changed part grow
%      as far as it needs to.
%
% OUTPUTS:
%
%      run: a structure with
%         Arcs     - one row per path of a corner: [lineA lineB tStart tEnd]
%         P0, V    - the corner is at P0 + V*t at cut t
%         Reflex   - true where the corner points inward
%         Events   - the events, in order, in the form an update needs
%         Start    - the corners at cut 0 and their order
%         Ntests   - corner-against-wall tests made
%         Ncollapse- wall-vanishing times computed
%         Nnew     - events computed; Nkept: events kept from Old
%         Nrejoined- changed corners that came back onto an old path
%         ChangedArc - true for paths that were at some time "changed"
%         Spread   - true if a corner between walls outside Allowed changed
%         Finished - false if corners were left with no next event
%
% DEPENDENCIES: none
%
% This function was written on 2026_12_26 by S. Brennan (drafted with Claude)
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - wrote the code (VertexSkeleton W056)

% TO-DO:
% - No rule for two parallel walls that meet along their length, or for
%   several unrelated events at one point: such shapes stop with
%   VSkelStudy:parallelWalls or may be wrong

arguments
    shape
    options.Old = []
    options.Allowed = []
end

%% Main code
lines = shape.Lines;
tolTime  = 1e-10*shape.Size;  % events this close are taken as simultaneous
tolPlace = 1e-9*shape.Size;   % a corner this close to a wall's end is on it
Nlines = size(lines,1);
old = options.Old;
hasOld = ~isempty(old);
allowed = options.Allowed(:);
isFixedRegion = ~isempty(allowed);

% The corners, one row each; new ones are added at the end
A = zeros(0,1); B = A; T0 = A; T1 = A; P0 = zeros(0,2); V = P0;
reflex = false(0,1); alive = reflex; wasChanged = reflex;
nextOf = A; prevOf = A; oldOf = A;      % oldOf: the matching old corner, or 0
collapseDoneFor = A;                    % the wall end its vanishing was computed with
tested = false(0,Nlines);

queue = zeros(0,4);                     % [time kind first second]
events = struct('t',{},'kind',{},'in',{},'born',{},'died',{},'links',{});
Ntests = 0; Ncollapse = 0; Nnew = 0; Nkept = 0; Nrejoined = 0;
spread = false; now = 0;

% The corners at cut 0
for ithLoop = 1:numel(shape.Loops)
    loop = shape.Loops{ithLoop}; n = numel(loop);
    ids = zeros(1,n);
    for k = 1:n
        ids(k) = addCorner(loop(k), loop(mod(k,n)+1), 0);
    end
    nextOf(ids) = ids([2:n 1]); prevOf(ids) = ids([n 1:n-1]);
end
start.N = numel(A); start.nextOf = nextOf; start.prevOf = prevOf;

% The old skeleton at cut 0. Its own links are carried along, so that "this
% wall front is the same as before" can be asked at any time
if hasOld
    No = size(old.Arcs,1);
    oAlive = false(No,1); oAlive(1:old.Start.N) = true;
    oNext = zeros(No,1);
    oNext(1:old.Start.N) = old.Start.nextOf;
    newOf = zeros(No,1);
    oldTimes = [old.Events.t];
else
    oAlive = false(0,1); oNext = zeros(0,1); newOf = zeros(0,1); oldTimes = [];
end
ithOld = 1;
rejoin();
Nrejoined = 0; % matches at cut 0 are not "coming back"
refresh();

% Follow the events in order
maxEvents = 200 + 20*start.N; count = 0; isPending = false;
while any(alive)
    if count>maxEvents + numel(oldTimes), break, end
    [tQueue, row] = nextInQueue();
    if ithOld<=numel(oldTimes) && oldTimes(ithOld)<=tQueue + tolTime
        followOldEvent(old.Events(ithOld));
        ithOld = ithOld + 1; count = count + 1; isPending = true;
    elseif isfinite(tQueue)
        candidate = queue(row,:); queue(row,:) = [];
        now = max(now, tQueue);
        if tryNewEvent(candidate), count = count + 1; isPending = true; end
    else
        break % corners left, but nothing more happens
    end
    % Finish everything that happens at this same cut first. Otherwise a
    % corner that ends in the same event in both skeletons counts as changed
    % for no time at all, and is tested against every wall for nothing
    tOld = inf;
    if ithOld<=numel(oldTimes), tOld = oldTimes(ithOld); end
    if min([tOld; queue(:,1)])<=now + tolTime, continue, end
    if isPending
        queue = queue(alive(queue(:,3)),:); % corners that are gone have no more events
        rejoin(); refresh(); isPending = false;
    end
end

run.Arcs = [A B T0 T1]; run.P0 = P0; run.V = V; run.Reflex = reflex;
run.Events = events; run.Start = start;
run.Ntests = Ntests; run.Ncollapse = Ncollapse; run.Nnew = Nnew; run.Nkept = Nkept;
run.Nrejoined = Nrejoined; run.ChangedArc = wasChanged;
run.Spread = spread; run.Finished = ~any(alive);

%% Functions follow (nested: they share the variables above)

    function id = addCorner(a, b, t)
        % A new corner between lines a and b, born at cut t. Its path is
        % fixed by its two lines
        M = lines([a b],1:2);
        dirs = [M(:,2) -M(:,1)];
        turn = dirs(1,1)*dirs(2,2) - dirs(1,2)*dirs(2,1);
        if abs(turn)<1e-9
            error('VSkelStudy:parallelWalls','Lines %d and %d are parallel and meet.',a,b);
        end
        id = numel(A)+1;
        A(id,1) = a; B(id,1) = b; T0(id,1) = t; T1(id,1) = NaN;
        P0(id,:) = (M\lines([a b],3))'; V(id,:) = (M\[1;1])';
        reflex(id,1) = turn<0; alive(id,1) = true; wasChanged(id,1) = false;
        nextOf(id,1) = 0; prevOf(id,1) = 0; oldOf(id,1) = 0; collapseDoneFor(id,1) = 0;
        tested(id,1:Nlines) = false;
    end

    function flag = sameLine(a, b)
        flag = a==b || (lines(a,1:2)*lines(b,1:2)'>0 && all(abs(lines(a,:)-lines(b,:))<1e-12*max(1,shape.Size)));
    end

    function kill(id)
        alive(id) = false; T1(id) = now;
        if oldOf(id)>0, newOf(oldOf(id)) = 0; end
        oldOf(id) = 0;
    end

    function [born, record] = apply(kind, in)
        % Do one event on the new front. in = [u w] for a vanishing wall from
        % corner u to corner w; [v u w] for corner v hitting the wall u to w
        links = zeros(0,2);
        if kind==1
            u = in(1); w = in(2); died = in;
            kill(u); kill(w);
            [born, links] = joinAcross(prevOf(u), A(u), B(w), nextOf(w), links);
            touched = [prevOf(nextOf(w)) nextOf(w)];
        else
            v = in(1); u = in(2); w = in(3); e = B(u);
            died = v; % the hit wall's own end corners go on
            before = prevOf(v); after = nextOf(v);
            kill(v);
            born = [0 0];
            [born(1), links] = joinAcross(before, A(v), e, w, links);
            [born(2), links] = joinAcross(u, e, B(v), after, links);
            touched = [w after];
        end
        % A loop of one or two corners has no area left
        for y = touched
            if alive(y) && nextOf(nextOf(y))==y
                other = nextOf(y);
                died = [died y other]; %#ok<AGROW>
                kill(y); if other~=y, kill(other); end
            end
        end
        record = struct('t',now,'kind',kind,'in',in,'born',born,'died',died,'links',links);
        events(end+1) = record;
    end

    function [id, links] = joinAcross(before, a, b, after, links)
        % Corner before, then line a, then line b, then corner after
        if sameLine(a,b)
            id = 0;
            nextOf(before) = after; prevOf(after) = before;
            links = [links; before after];
        else
            id = addCorner(a, b, now);
            nextOf(before) = id; prevOf(id) = before; nextOf(id) = after; prevOf(after) = id;
            links = [links; before id; id after];
        end
    end

    function followOldEvent(E)
        now = max(now, E.t);
        in = newOf(E.in);
        applies = all(in>0);
        if applies
            applies = nextOf(in(end-1))==in(end) && oNext(E.in(end-1))==E.in(end);
        end
        % The old front moves on
        oAlive(E.born(E.born>0)) = true;
        if applies
            bornNew = apply(E.kind, in(:)');
            Nkept = Nkept + 1;
        end
        oNext(E.links(:,1)) = E.links(:,2);
        if applies
            for k = 1:numel(E.born)
                if E.born(k)>0 && bornNew(k)>0 && alive(bornNew(k))
                    oldOf(bornNew(k)) = E.born(k); newOf(E.born(k)) = bornNew(k);
                end
            end
        end
        % Old corners that end here but live on in the new shape have no old
        % path to follow any more
        for o = unique(E.died)
            oAlive(o) = false;
            y = newOf(o);
            if y>0
                newOf(o) = 0; oldOf(y) = 0;
            end
        end
    end

    function done = tryNewEvent(c)
        done = false;
        if c(2)==1
            u = c(3); w = c(4);
            if ~alive(u) || ~alive(w) || nextOf(u)~=w, return, end
            if edgeIsOld(u), collapseDoneFor(u) = 0; return, end
            apply(1,[u w]);
        else
            v = c(3); e = c(4);
            if ~alive(v), return, end
            u = frontAt(e, P0(v,:) + V(v,:)*now);
            if u==0, return, end
            if oldOf(v)>0 && edgeIsOld(u), tested(v,e) = false; return, end
            apply(2,[v u nextOf(u)]);
        end
        Nnew = Nnew + 1; done = true;
    end

    function u = frontAt(e, p)
        % The live wall front of line e that holds the point p, by its first
        % corner; 0 if none does
        dir = [lines(e,2) -lines(e,1)];
        u = 0;
        for y = find(alive & B==e)'
            w = nextOf(y);
            s = (p - P0(y,:) - V(y,:)*now)*dir'; r = (P0(w,:) + V(w,:)*now - p)*dir';
            if s>=-tolPlace && r>=-tolPlace, u = y; return, end
        end
    end

    function flag = edgeIsOld(u)
        w = nextOf(u);
        flag = oldOf(u)>0 && oldOf(w)>0 && oNext(oldOf(u))==oldOf(w);
    end

    function rejoin()
        % A changed corner between the same two lines as a live old corner
        % is on that corner's path: from here on its future is the old one
        if ~hasOld, return, end
        mine = find(alive & oldOf==0); theirs = find(oAlive & newOf==0);
        if isempty(mine) || isempty(theirs), return, end
        [found, at] = ismember([A(mine) B(mine)], old.Arcs(theirs,1:2), 'rows');
        for k = find(found)'
            o = theirs(at(k));
            if newOf(o)==0
                newOf(o) = mine(k); oldOf(mine(k)) = o;
                Nrejoined = Nrejoined + 1;
            end
        end
    end

    function refresh()
        % Compute the possible next events of everything that is changed
        live = find(alive)';
        isOldEdge = false(1,numel(live));
        for k = 1:numel(live), isOldEdge(k) = edgeIsOld(live(k)); end
        changed = live(oldOf(live)==0);
        wasChanged(changed) = true;
        if isFixedRegion && any(~allowed(A(changed)) | ~allowed(B(changed)))
            spread = true;
        end
        % Walls with a changed front: when do they vanish?
        for u = live(~isOldEdge)
            if collapseDoneFor(u)~=nextOf(u), computeCollapse(u); end
        end
        % Changed inward corners against every live wall; unchanged ones only
        % against the changed walls
        liveLines = unique(B(live))';
        changedLines = unique(B(live(~isOldEdge)))';
        for v = live(reflex(live))
            if oldOf(v)==0
                against = liveLines;
                if isFixedRegion, against = against(allowed(against)); end
            else
                against = changedLines; % also corners outside a fixed region: its fronts may come to them
            end
            against = against(~tested(v,against) & against~=A(v) & against~=B(v));
            if ~isempty(against), computeHits(v, against); end
        end
    end

    function computeCollapse(u)
        w = nextOf(u); e = B(u);
        collapseDoneFor(u) = w; Ncollapse = Ncollapse + 1;
        dir = [lines(e,2) -lines(e,1)];
        rate = (V(w,:)-V(u,:))*dir';
        len0 = (P0(w,:)-P0(u,:))*dir';
        lenNow = len0 + rate*now;
        if lenNow<=tolPlace && rate<=1e-9
            t = now;
        elseif rate<0
            t = max(now, -len0/rate);
        else
            return
        end
        queue(end+1,:) = [t 1 u w];
    end

    function computeHits(v, against)
        Ntests = Ntests + numel(against);
        tested(v,against) = true;
        N = lines(against,1:2);
        closing = 1 - N*V(v,:)';                 % how fast the gap closes
        gap0 = N*P0(v,:)' - lines(against,3);    % the gap at cut 0
        t = gap0./closing;
        ok = closing>0 & t>=now-tolTime;
        if any(ok)
            queue = [queue; max(now,t(ok)) 2*ones(nnz(ok),1) v*ones(nnz(ok),1) against(ok)'];
        end
    end

    function [t, row] = nextInQueue()
        % The earliest candidate; a vanishing wall goes before a hit at the
        % same time
        if isempty(queue), t = inf; row = 0; return, end
        t = min(queue(:,1));
        tied = find(queue(:,1)<=t+1e-13*shape.Size);
        [~, first] = min(queue(tied,2));
        row = tied(first);
        t = queue(row,1);
    end
end
