%% visualise_contact_method.m
% ------------------------------------------------------------------------
% Two figures explaining the surface-to-surface contact-area test on real
% STL geometry. Classification now comes directly from
% computeContactArea_STS_hybrid (whole-triangle, no clipping):
%   For each SLAVE triangle, its centroid is matched to the nearest MASTER
%   triangle (K = 1). The signed distance to that triangle's plane and the
%   point-triangle distance classify the whole triangle:
%     centroid behind master plane      -> PENETRATION (whole triangle)
%     else d(centroid, master) <= tol   -> SURFACE     (whole triangle)
%     else                              -> NOT IN CONTACT
%
% FIGURE 1: 3D overview, contact triangles coloured (no annotations).
% FIGURE 2: thin-slab SECTION through the contact, showing mesh triangles,
%           their centroids, and lines from each slave centroid to the
%           nearest point on the matched master triangle.
%
% Requires computeContactArea_STS_hybrid on the path.
% ------------------------------------------------------------------------

clear; clc; close all;

%% ===================== USER SETTINGS =====================
masterFile = fullfile('model','50mm cube 4 iterations.stl');    % fixed surface M
slaveFile  = fullfile('model','Sphere 50mm diameter 3 it.stl'); % moving surface

tol_mm         = 0.50;   % tolerance tau (mm)
penetration_mm = 5.0;   % how far the slave is pushed INTO the master (mm)
stackAxis      = 3;      % stack slave onto master along: 1=X, 2=Y, 3=Z
flipMasterIn   = false;  % flip if penetration / outside come out inverted

roiPad_mm      = 3.0;    % padding (mm) around the contact region (zoom only)
slabHalf_mm    = 1.0;    % half-thickness of the SECTION slab (Figure 2)

% Visual style
penColor  = [0.95 0.45 0.10];   % penetration  (orange)
surfColor = [0.15 0.65 0.25];   % surface       (green)
noneColor = [0.55 0.55 0.55];   % not in contact (grey)

%% ===================== LOAD + PLACE =====================
[Fm, Vm] = readSTL(masterFile);
[Fs, Vs] = readSTL(slaveFile);
fprintf('Master: %d faces.  Slave: %d faces.\n', size(Fm,1), size(Fs,1));

cM = mean(Vm,1);  cS = mean(Vs,1);
shift = cM - cS;  shift(stackAxis) = 0;        % centre slave over master in-plane
Vs = Vs + shift;
mTop = max(Vm(:,stackAxis));  sBottom = min(Vs(:,stackAxis));
Vs(:,stackAxis) = Vs(:,stackAxis) + (mTop - sBottom) - penetration_mm;

master = buildBody(Fm, Vm);
slave  = buildBody(Fs, Vs);

% Give the hybrid function the face data explicitly so flipMasterIn is honoured
master.faceNormals = master.triNormal;
if flipMasterIn, master.faceNormals = -master.faceNormals; end
master.kdtreeFaces = master.kdtree;

%% ===================== CLASSIFY VIA HYBRID FUNCTION =====================
res = computeContactArea_STS_hybrid_1(master, slave, tol_mm);

nS  = size(slave.F,1);
cls = zeros(nS,1);
cls(res.penMask) = 2;     % penetration
cls(res.tolMask) = 1;     % surface (within tolerance, not penetrating)

A_pen  = res.penetrationArea;
A_surf = res.contactArea - res.penetrationArea;
fprintf(['Contact: %d penetration + %d surface tris.  ' ...
         'A_contact = %.3f mm^2\n'], nnz(cls==2), nnz(cls==1), res.contactArea);

% ROI (for zoom / scatter only)
roiMin = max(slave.bbox(:,1), master.bbox(:,1)) - (roiPad_mm + tol_mm);
roiMax = min(slave.bbox(:,2), master.bbox(:,2)) + (roiPad_mm + tol_mm);
inROI  = all(slave.triCentroid >= roiMin' & slave.triCentroid <= roiMax', 2);
cand   = find(inROI);

% Nearest master triangle (K = 1) and closest point on it, for Figure 2 lines.
% This mirrors the matching used inside the hybrid function.
Am = Vm(Fm(:,1),:);  Bm = Vm(Fm(:,2),:);  Cm = Vm(Fm(:,3),:);
cp = nan(nS,3);
if ~isempty(cand)
    idxC = knnsearch(master.kdtree, slave.triCentroid(cand,:), 'K', 1);
    for ii = 1:numel(cand)
        t = cand(ii);  q = slave.triCentroid(t,:);  j = idxC(ii);
        [~, p] = closestPointOnTriangle(q, Am(j,:), Bm(j,:), Cm(j,:));
        cp(t,:) = p;
    end
end

%% ===================== FIGURE 1 : 3D OVERVIEW (no annotations) =====================
figure('Color','w','Name','Contact overview'); ax = gca; hold(ax,'on');
axis(ax,'equal'); axis(ax,'off'); view(ax,3);
title(sprintf('\\tau = %.2f mm,  penetration = %.2f mm,  A_{contact} = %.2f mm^2', ...
              tol_mm, penetration_mm, res.contactArea));
faceC = repmat(noneColor,nS,1);
faceC(cls==1,:) = repmat(surfColor,nnz(cls==1),1);
faceC(cls==2,:) = repmat(penColor, nnz(cls==2),1);
faceA = repmat(0.15,nS,1);  faceA(cls>0) = 0.95;
patch('Faces',Fs,'Vertices',Vs,'FaceVertexCData',faceC,'FaceColor','flat', ...
'FaceVertexAlphaData',faceA,'FaceAlpha','flat','AlphaDataMapping','none', ...
'EdgeColor',[0.3 0.3 0.3],'LineWidth',0.1,'Parent',ax);
scatterByClass(slave.triCentroid(cand,:), cls(cand), penColor, surfColor, noneColor);
xlim([roiMin(1)-roiPad_mm roiMax(1)+roiPad_mm]);
ylim([roiMin(2)-roiPad_mm roiMax(2)+roiPad_mm]);
zlim([roiMin(3)-roiPad_mm roiMax(3)+roiPad_mm]);
camlight('headlight'); lighting(ax,'gouraud');
h(1)=plot3(nan,nan,nan,'o','MarkerFaceColor',penColor,'MarkerEdgeColor','k');
h(2)=plot3(nan,nan,nan,'o','MarkerFaceColor',surfColor,'MarkerEdgeColor','k');
h(3)=plot3(nan,nan,nan,'o','MarkerFaceColor',noneColor,'MarkerEdgeColor','k');
legend(h,{'penetration','surface (d \leq \tau)','not in contact'},'Location','northeastoutside');
hold(ax,'off');

%% ===================== FIGURE 2 : SECTION (the method) =====================
inPlane  = setdiff(1:3, stackAxis);
slabAxis = inPlane(1);     % cutting-plane normal (into the screen)
uax      = inPlane(2);     % horizontal axis of the section
wax      = stackAxis;      % vertical axis of the section

% plane through the deepest penetration (so it captures both regimes)
if any(cls==2),     c0 = mean(slave.triCentroid(cls==2,:),1);
elseif any(cls>0),  c0 = mean(slave.triCentroid(cls>0,:),1);
else,               c0 = 0.5*(roiMin+roiMax)';
end
planeCoord = c0(slabAxis);

% slave triangles (already classified) inside the slab
slabS = cand(abs(slave.triCentroid(cand,slabAxis) - planeCoord) <= slabHalf_mm);
% master triangles inside the slab and near the contact (for the section line)
mc = master.triCentroid;
slabM = find(abs(mc(:,slabAxis)-planeCoord) <= slabHalf_mm & ...
             mc(:,uax) >= roiMin(uax)-roiPad_mm & mc(:,uax) <= roiMax(uax)+roiPad_mm & ...
             mc(:,wax) >= roiMin(wax)-roiPad_mm & mc(:,wax) <= roiMax(wax)+roiPad_mm);

if isempty(slabS)
    warning('No slave triangles in the slab - increase slabHalf_mm.');
end

figure('Color','w','Name','Contact method (section)'); axS = gca; hold(axS,'on');
axis(axS,'equal'); box(axS,'on'); grid(axS,'on');
xlabel(sprintf('%s (mm)', axisName(uax)));
ylabel(sprintf('%s (mm)', axisName(wax)));
title(sprintf('Section through contact:  \\tau = %.2f mm', tol_mm));

% mesh triangles in section (edges only)
plotTriEdges2D(master.F, master.V, slabM, uax, wax, [0.55 0.55 0.60], 0.5);
plotTriEdges2D(slave.F,  slave.V,  slabS, uax, wax, [0.25 0.25 0.25], 0.5);

% lines from each slave centroid q to the nearest point on the matched master triangle
for t = slabS'
    q = slave.triCentroid(t,:);  p = cp(t,:);
    if any(isnan(p)), continue; end
    if cls(t) > 0
        plot([q(uax) p(uax)],[q(wax) p(wax)],'-','Color',surfColor,'LineWidth',1.2);
    else
        plot([q(uax) p(uax)],[q(wax) p(wax)],'--','Color',[0.7 0.7 0.7],'LineWidth',0.8);
    end
    plot(p(uax),p(wax),'o','MarkerEdgeColor','k','MarkerFaceColor','w','MarkerSize',4);
end

% centroids
plot(mc(slabM,uax), mc(slabM,wax), 's', 'MarkerEdgeColor',[0.4 0.4 0.45], ...
     'MarkerFaceColor','none','MarkerSize',4);              % master centroids
scatter2ByClass(slave.triCentroid(slabS,:), cls(slabS), uax, wax, penColor, surfColor, noneColor);

% zoom to the slab slave region
if ~isempty(slabS)
    uu = slave.triCentroid(slabS,uax);  ww = slave.triCentroid(slabS,wax);
    xlim([min(uu)-roiPad_mm max(uu)+roiPad_mm]);
    ylim([min(ww)-roiPad_mm max(ww)+roiPad_mm]);
end
g(1)=plot(nan,nan,'o','MarkerFaceColor',penColor,'MarkerEdgeColor','k');
g(2)=plot(nan,nan,'o','MarkerFaceColor',surfColor,'MarkerEdgeColor','k');
g(3)=plot(nan,nan,'o','MarkerFaceColor',noneColor,'MarkerEdgeColor','k');
g(4)=plot(nan,nan,'s','MarkerEdgeColor',[0.4 0.4 0.45],'MarkerFaceColor','none');
legend(g,{'penetrating centroid','surface centroid (d\leq\tau)', ...
          'not-in-contact centroid','master centroids'},'Location','northeastoutside');
hold(axS,'off');

%% ===================== LOCAL FUNCTIONS =====================
function [F,V] = readSTL(fname)
    assert(exist(fname,'file')==2, 'STL not found: %s', fname);
    TR = stlread(fname);
    if isa(TR,'triangulation') || isa(TR,'delaunayTriangulation')
        F = double(TR.ConnectivityList);  V = double(TR.Points);
    else
        [F,V] = stlread(fname);  F = double(F);  V = double(V);
    end
end

function body = buildBody(F,V)
    F = double(F); V = double(V);
    v1 = V(F(:,1),:); v2 = V(F(:,2),:); v3 = V(F(:,3),:);
    body.F = F;  body.V = V;
    body.triCentroid = (v1+v2+v3)/3;
    body.centroids   = body.triCentroid;     % alias for the hybrid function
    n = cross(v2-v1, v3-v1, 2);
    body.triArea = 0.5*sqrt(sum(n.^2,2));
    body.areas   = body.triArea;             % alias for the hybrid function
    nz = vecnorm(n,2,2);  nz(nz==0) = 1;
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

function scatterByClass(C, cls, penC, surfC, noneC)
    if any(cls==0), plot3(C(cls==0,1),C(cls==0,2),C(cls==0,3),'.','Color',noneC,'MarkerSize',6); end
    if any(cls==1), plot3(C(cls==1,1),C(cls==1,2),C(cls==1,3),'.','Color',surfC,'MarkerSize',10); end
    if any(cls==2), plot3(C(cls==2,1),C(cls==2,2),C(cls==2,3),'.','Color',penC,'MarkerSize',10); end
end

function scatter2ByClass(C, cls, uax, wax, penC, surfC, noneC)
    if any(cls==0), plot(C(cls==0,uax),C(cls==0,wax),'o','MarkerFaceColor',noneC,'MarkerEdgeColor','k','MarkerSize',5); end
    if any(cls==1), plot(C(cls==1,uax),C(cls==1,wax),'o','MarkerFaceColor',surfC,'MarkerEdgeColor','k','MarkerSize',6); end
    if any(cls==2), plot(C(cls==2,uax),C(cls==2,wax),'o','MarkerFaceColor',penC,'MarkerEdgeColor','k','MarkerSize',6); end
end

function plotTriEdges2D(F,V,sel,uax,wax,col,lw)
    if isempty(sel), return; end
    Fs = F(sel,:);  K = size(Fs,1);
    U = [V(Fs(:,1),uax) V(Fs(:,2),uax) V(Fs(:,3),uax) V(Fs(:,1),uax) nan(K,1)]';
    W = [V(Fs(:,1),wax) V(Fs(:,2),wax) V(Fs(:,3),wax) V(Fs(:,1),wax) nan(K,1)]';
    plot(U(:), W(:), '-', 'Color', col, 'LineWidth', lw);
end

function s = axisName(ax)
    names = {'X','Y','Z'};  s = names{ax};
end