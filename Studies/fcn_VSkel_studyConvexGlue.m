% fcn_VSkel_studyConvexGlue.m
% A research study of 2026-12-16 (drafted with Claude), moved into the repo
% on 2026-12-17 (Q172 A, D069) so it can be rerun: see Studies/README.md.
% Not on the path. Run from MATLAB with run('<repo>/Studies/fcn_VSkel_studyConvexGlue.m').
function out = fcn_VSkel_studyConvexGlue(v, t)
% fcn_VSkel_studyConvexGlue (drafted with Claude, 2026-12-16, card W047): the
% shape at cut t from bisector cuts and the real-walls rule, with no
% skeleton. Same helpers as claudeRun_convexW047.m. v: open loop, N x 2.
v = fcn_INTERNAL_clean(v);
reflex = find(fcn_INTERNAL_isReflex(v));
pieces = fcn_INTERNAL_bisectorCuts(v, reflex);
out = fcn_INTERNAL_glueRealWalls(pieces, v, t);
end

function v = fcn_INTERNAL_clean(v)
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
if isequal(v(1,:),v(end,:)), v = v(1:end-1,:); end
prev = circshift(v,1); next = circshift(v,-1);
cr = (v(:,1)-prev(:,1)).*(next(:,2)-v(:,2)) - (v(:,2)-prev(:,2)).*(next(:,1)-v(:,1));
flag = cr < -1e-12*max(range(v,1))^2;
end

function pieces = fcn_INTERNAL_bisectorCuts(v, reflexIdx)
pieces = {v};
for r = reflexIdx'
    corner = v(r,:);
    for p = 1:numel(pieces)
        P = pieces{p};
        j = find(vecnorm(P - corner,2,2) < 1e-12, 1);
        if isempty(j), continue, end
        flags = fcn_INTERNAL_isReflex(P);
        if ~flags(j), break, end
        n = size(P,1);
        u1 = P(mod(j-2,n)+1,:) - corner; u1 = u1/norm(u1);
        u2 = P(mod(j,n)+1,:) - corner;   u2 = u2/norm(u2);
        d = -(u1+u2); if norm(d)<1e-12, d = [-u1(2) u1(1)]; end
        d = d/norm(d);
        [hit, e] = fcn_INTERNAL_rayHit(P, j, d);
        if isempty(hit), break, end
        [A, B] = fcn_INTERNAL_split(P, j, hit, e);
        pieces(p) = []; pieces = [pieces {A, B}]; %#ok<AGROW>
        break
    end
end
end

function [hit, edgeIdx] = fcn_INTERNAL_rayHit(P, j, d)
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
n = size(P,1); idx = @(k) mod(k-1,n)+1;
A = P(j,:); k = j;
while k ~= e, k = idx(k+1); A(end+1,:) = P(k,:); end %#ok<AGROW>
A(end+1,:) = hit;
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

function out = fcn_INTERNAL_glueRealWalls(pieces, v, t)
out = polyshape();
sizeShape = max(range(v,1)); big = 10*sizeShape;
for p = 1:numel(pieces)
    P = pieces{p}; shape = polyshape(P);
    n = size(P,1);
    for e = 1:n
        a = P(e,:); b = P(mod(e,n)+1,:);
        if ~fcn_INTERNAL_onOutline(a, b, v, 1e-9*sizeShape), continue, end
        dir = (b-a)/norm(b-a); inward = [-dir(2) dir(1)];
        a2 = a + t*inward;
        half = polyshape([a2 - big*dir; a2 + big*dir; a2 + big*dir + big*inward; a2 - big*dir + big*inward]);
        shape = intersect(shape, half);
    end
    out = union(out, shape);
end
end

function flag = fcn_INTERNAL_onOutline(a, b, v, tol)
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
