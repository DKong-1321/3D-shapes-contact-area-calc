% src/computeContactArea_STS_hybrid.m
% -------------------------------------------------------------------------
% Whole-triangle (binary) contact test
%
% For each secondary (slave) triangle, its centroid q is taken as the sample
% point. The nearest primary (master) triangle is found, and the signed
% distance of q to that triangle's plane decides the classification:
%
%   q behind the master plane (penetrating) -> whole triangle -> A_penetration
%   else if distance(q, master) <= tol       -> whole triangle -> A_surface
%   else                                      -> not in contact
%
% Outputs (same fields as before so existing scripts are unaffected):
%   results.contactArea     = A_surface + A_penetration   (hybrid total)
%   results.penetrationArea = A_penetration               (penetration only)
%   results.contactMask     = penetrating OR within-tol slave triangles
%   results.penMask         = penetrating slave triangles
%   results.tolMask         = within-tolerance (non-penetrating) slave triangles
% -------------------------------------------------------------------------
function results = computeContactArea_STS_hybrid_1(master, slave, tol, opts)
if nargin < 3 || isempty(tol), tol = 0.2; end
if nargin < 4, opts = struct(); end % kept for signature compatibility

master = ensureBodyFields_fast(master);
slave  = ensureBodyFields_fast(slave);

if ~isfield(master,'faceNormals') || isempty(master.faceNormals)
    master.faceNormals = faceNormalsFromFV(master.F, master.V);
end
if ~isfield(master,'kdtreeFaces') || isempty(master.kdtreeFaces)
    master.kdtreeFaces = KDTreeSearcher(master.centroids);
end

[Apen, Atol, maskPen, maskTol] = computeBinaryArea(master, slave, tol);

results = struct();
results.contactArea     = Apen + Atol;     % whole-triangle hybrid total
results.penetrationArea = Apen;            % penetration only
results.penMask         = maskPen;         % penetrating triangles
results.tolMask         = maskTol;         % within-tol (non-penetrating) triangles
results.contactMask     = maskPen | maskTol;
end


function [Apen, Atol, maskPen, maskTol] = computeBinaryArea(master, slave, tol)
% Sample point for each slave triangle = its centroid
q = slave.centroids;
nS = size(slave.F,1);

% Nearest master triangle for each slave centroid
idx = knnsearch(master.kdtreeFaces, q, 'K', 1);

% Master triangle vertices and plane data for the matched faces
Fm  = master.F(idx,:);
Am  = master.V(Fm(:,1),:);
Bm  = master.V(Fm(:,2),:);
Cm  = master.V(Fm(:,3),:);
Nm  = master.faceNormals(idx,:);

% Signed distance of q to the matched master plane:
%   s < 0  -> q lies behind the master surface (penetrating)
sgn = sum((q - Am) .* Nm, 2);

% True point-to-triangle distance of q (for the tolerance test)
d = zeros(nS,1);
for i = 1:nS
    d(i) = pointTriangleDistance(q(i,:), Am(i,:), Bm(i,:), Cm(i,:));
end

% Classification (whole triangle, no clipping)
maskPen = sgn < 0;                       % penetrating
maskTol = (~maskPen) & (d <= tol);       % within tolerance, not penetrating

Apen = sum(slave.areas(maskPen));
Atol = sum(slave.areas(maskTol));
end


function d = pointTriangleDistance(p, a, b, c)
% Euclidean distance from point p to triangle abc in 3D.
    ab = b - a; ac = c - a; ap = p - a;
    d1 = dot(ab, ap); d2 = dot(ac, ap);
    if d1 <= 0 && d2 <= 0, d = norm(ap); return; end
    bp = p - b; d3 = dot(ab, bp); d4 = dot(ac, bp);
    if d3 >= 0 && d4 <= d3, d = norm(bp); return; end
    vc = d1*d4 - d3*d2;
    if vc <= 0 && d1 >= 0 && d3 <= 0
        v = d1 / (d1 - d3); d = norm(p - (a + v*ab)); return;
    end
    cp = p - c; d5 = dot(ab, cp); d6 = dot(ac, cp);
    if d6 >= 0 && d5 <= d6, d = norm(cp); return; end
    vb = d5*d2 - d1*d6;
    if vb <= 0 && d2 >= 0 && d6 <= 0
        w = d2 / (d2 - d6); d = norm(p - (a + w*ac)); return;
    end
    va = d3*d6 - d5*d4;
    if va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0
        w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        d = norm(p - (b + w*(c - b))); return;
    end
    den = 1 / (va + vb + vc);
    v = vb * den; w = vc * den;
    d = norm(p - (a + ab*v + ac*w));
end


function N = faceNormalsFromFV(F,V)
v1 = V(F(:,1),:); v2 = V(F(:,2),:); v3 = V(F(:,3),:);
N = cross(v2 - v1, v3 - v1, 2);
nrm = sqrt(sum(N.^2,2)); nrm(nrm==0) = 1;
N = N ./ nrm;
end


function body = ensureBodyFields_fast(body)
if ~isfield(body,'centroids')
    if isfield(body,'triCentroid')
        body.centroids = body.triCentroid;
    else
        error('Body missing centroids/triCentroid.');
    end
end
if ~isfield(body,'areas')
    if isfield(body,'triArea')
        body.areas = body.triArea;
    else
        error('Body missing areas/triArea.');
    end
end
if ~isfield(body,'bbox') || isempty(body.bbox)
    V = body.V;
    body.bbox = [min(V(:,1)) max(V(:,1)); min(V(:,2)) max(V(:,2)); min(V(:,3)) max(V(:,3))];
end
end