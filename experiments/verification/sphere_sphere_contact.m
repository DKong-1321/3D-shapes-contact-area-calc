%% sphere_sphere_contact.m
% ------------------------------------------------------------------------
% Two spheres at a set penetration. The CONTACT AREA is shown as a single
% highlighted cap on the slave; the master is translucent so the penetration
% is visible. Mirrors computeContactArea_STS: a slave triangle counts as
% contact if its centroid is within tol of the master surface (penetrating
% triangles, i.e. centroid inside the master, are included).
%
% Runs from your STL if present, otherwise generates a clean UV sphere.
% Needs MATLAB (+ stlread, knnsearch/KDTreeSearcher when using the STL).
% ------------------------------------------------------------------------

clear; clc; close all;

%% ===================== SETTINGS =====================
sphereFile     = fullfile('model','Sphere 50mm diameter 3 it.stl'); % used for BOTH bodies
useSTL         = true;     % false -> generate a clean UV sphere instead
R_gen          = 25;       % radius (mm) used only if generating (50 mm dia)

penetration_mm = 5.0;      % overlap (mm)
tol_mm         = 0.5;      % contact tolerance tau (mm)
stackAxis      = 3;        % stack slave onto master along: 1=X 2=Y 3=Z
flipMasterIn   = false;    % set true if the cap appears on the wrong side
K_neighbours   = 25;

sphereCol  = [0.74 0.76 0.80];   % plain sphere grey
contactCol = [0.85 0.12 0.12];   % single contact highlight (bright red)
mAlpha     = 0.50;               % master transparency (half)
sAlpha     = 0.50;               % slave (non-contact) transparency (half)
exportPNG  = true;               % write a 300-dpi PNG for the report

%% ===================== BUILD TWO SPHERES =====================
if useSTL && exist(sphereFile,'file')==2
    [F,V] = readSTL(sphereFile);
else
    if useSTL, warning('STL not found, generating a UV sphere instead.'); end
    [F,V] = uvSphereMesh(R_gen, 60);
end
Fm = F; Vm = V;          % master
Fs = F; Vs = V;          % slave (same mesh, shifted below)

% place slave so it penetrates the master along stackAxis
cM = mean(Vm,1); cS = mean(Vs,1);
shift = cM - cS; shift(stackAxis) = 0; Vs = Vs + shift;
mTop = max(Vm(:,stackAxis)); sBottom = min(Vs(:,stackAxis));
Vs(:,stackAxis) = Vs(:,stackAxis) + (mTop - sBottom) - penetration_mm;

master = buildBody(Fm,Vm); slave = buildBody(Fs,Vs);
if flipMasterIn, master.triNormal = -master.triNormal; end

%% ===================== CLASSIFY CONTACT (single class) =====================
roiPad = 3;
roiMin = max(slave.bbox(:,1),master.bbox(:,1)) - (roiPad + tol_mm);
roiMax = min(slave.bbox(:,2),master.bbox(:,2)) + (roiPad + tol_mm);
inROI  = all(slave.triCentroid >= roiMin' & slave.triCentroid <= roiMax', 2);
cand   = find(inROI);

nS = size(slave.F,1);
isContact = false(nS,1);
Am = Vm(Fm(:,1),:); Bm = Vm(Fm(:,2),:); Cm = Vm(Fm(:,3),:);
for ii = 1:numel(cand)
    t = cand(ii); q = slave.triCentroid(t,:);
    nIdx = knnsearch(master.kdtree,q,'K',K_neighbours);
    bestD = inf; bestCP = q; bestJ = nIdx(1);
    for k = 1:numel(nIdx)
        j = nIdx(k);
        [d,p] = closestPointOnTriangle(q,Am(j,:),Bm(j,:),Cm(j,:));
        if d < bestD, bestD = d; bestCP = p; bestJ = j; end
    end
    s = dot(q - bestCP, master.triNormal(bestJ,:));   % <0 -> inside master
    isContact(t) = (s < 0) || (bestD <= tol_mm);      % penetration OR within tol
end
A_contact = sum(slave.triArea(isContact));
fprintf('Contact triangles: %d.  A_contact = %.2f mm^2\n', nnz(isContact), A_contact);

%% ===================== FIGURE : 3D (single contact cap) =====================
figure('Color','w','Name','Sphere-sphere contact'); ax = gca; hold(ax,'on');
axis(ax,'equal'); axis(ax,'off'); view(ax,-55,18);

% master, translucent
patch('Faces',Fm,'Vertices',Vm,'FaceColor',sphereCol,'EdgeColor','none', ...
      'FaceAlpha',mAlpha,'Parent',ax);

% slave: contact faces opaque + blue, the rest translucent grey
faceC = repmat(sphereCol,nS,1);  faceC(isContact,:) = repmat(contactCol,nnz(isContact),1);
faceA = repmat(sAlpha,nS,1);     faceA(isContact)   = 0.95;
patch('Faces',Fs,'Vertices',Vs,'FaceVertexCData',faceC,'FaceColor','flat', ...
      'FaceVertexAlphaData',faceA,'FaceAlpha','flat','AlphaDataMapping','none', ...
      'EdgeColor',[0.30 0.30 0.35],'EdgeAlpha',0.5,'LineWidth',0.2,'Parent',ax);

camlight(ax,'headlight'); camlight(ax,'left');
lighting(ax,'gouraud');  material(ax,'dull');
hold(ax,'off');

if exportPNG
    exportgraphics(ax,'sphere_sphere_contact.png','Resolution',300, ...
                   'BackgroundColor','white');
end

%% ===================== LOCAL FUNCTIONS =====================
function [F,V] = readSTL(fname)
    TR = stlread(fname);
    if isa(TR,'triangulation') || isa(TR,'delaunayTriangulation')
        F = double(TR.ConnectivityList);  V = double(TR.Points);
    else
        [F,V] = stlread(fname);  F = double(F);  V = double(V);
    end
end

function [F,V] = uvSphereMesh(R,n)
    u = linspace(0,2*pi,2*n+1);  v = linspace(0,pi,n+1);
    [U,Vv] = meshgrid(u,v);                 % size rows x cols
    X = R*sin(Vv).*cos(U);  Y = R*sin(Vv).*sin(U);  Z = R*cos(Vv);
    V = [X(:) Y(:) Z(:)];
    [rows,cols] = size(U);
    [Rr,Cc] = ndgrid(1:rows-1, 1:cols-1);
    a = (Cc-1)*rows + Rr;  b = a+1;  c = a+rows;  d = a+rows+1;
    F = [a(:) b(:) d(:); a(:) d(:) c(:)];
end

function body = buildBody(F,V)
    F = double(F); V = double(V);
    v1 = V(F(:,1),:); v2 = V(F(:,2),:); v3 = V(F(:,3),:);
    body.F = F;  body.V = V;
    body.triCentroid = (v1+v2+v3)/3;
    n = cross(v2-v1, v3-v1, 2);
    body.triArea = 0.5*sqrt(sum(n.^2,2));
    nz = vecnorm(n,2,2); nz(nz==0) = 1;
    body.triNormal = n./nz;
    body.bbox = [min(V)' max(V)'];
    body.kdtree = KDTreeSearcher(body.triCentroid);
end

function [d,cpt] = closestPointOnTriangle(p,a,b,c)
    ab=b-a; ac=c-a; ap=p-a;  d1=dot(ab,ap); d2=dot(ac,ap);
    if d1<=0 && d2<=0, cpt=a; d=norm(p-a); return; end
    bp=p-b; d3=dot(ab,bp); d4=dot(ac,bp);
    if d3>=0 && d4<=d3, cpt=b; d=norm(p-b); return; end
    vc=d1*d4-d3*d2;
    if vc<=0 && d1>=0 && d3<=0, v=d1/(d1-d3); cpt=a+v*ab; d=norm(p-cpt); return; end
    cpv=p-c; d5=dot(ab,cpv); d6=dot(ac,cpv);
    if d6>=0 && d5<=d6, cpt=c; d=norm(p-c); return; end
    vb=d5*d2-d1*d6;
    if vb<=0 && d2>=0 && d6<=0, w=d2/(d2-d6); cpt=a+w*ac; d=norm(p-cpt); return; end
    va=d3*d6-d5*d4;
    if va<=0 && (d4-d3)>=0 && (d5-d6)>=0
        w=(d4-d3)/((d4-d3)+(d5-d6)); cpt=b+w*(c-b); d=norm(p-cpt); return;
    end
    den=1/(va+vb+vc); v=vb*den; w=vc*den; cpt=a+ab*v+ac*w; d=norm(p-cpt);
end