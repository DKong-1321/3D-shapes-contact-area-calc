% diagram_contactAlgorithm.m
% -------------------------------------------------------------------------
% Three-panel methodological diagram for the poster, showing:
%   (a) Two 3D surfaces with the lower one penetrating the upper one,
%       with a box marking the section-view region of interest.
%   (b) Section view through that region showing the two surfaces and
%       how they overlap.
%   (c) Annotated zoom of the mesh triangles, signed distance d, tolerance
%       band, and triangle colour-coded by contact state.
%
% Output:
%   diagram_contactAlgorithm.png   (high-res PNG for the poster)
% -------------------------------------------------------------------------

clear; clc; close all;

%% ----------- STYLE -----------
col_master  = [0.55 0.70 0.85];   % blue-ish
col_slave   = [0.85 0.70 0.55];   % tan
col_noCont  = [0.85 0.85 0.85];   % grey - not in contact
col_inCont  = [1.00 0.20 0.20];   % bright red - within tolerance
col_pen     = [0.55 0.10 0.10];   % dark red - penetrating
col_tol     = [0.10 0.45 0.10];   % green - tolerance band line
edgeBlack   = [0 0 0];
fs.title    = 14;
fs.label    = 12;
fs.anno     = 11;

fig = figure('Color','w', 'Position', [50 50 1500 520]);

%% ===================== PANEL A: 3D OVERVIEW =============================
ax1 = subplot(1,3,1);
hold(ax1,'on'); axis(ax1,'equal'); grid(ax1,'on'); box(ax1,'on');
view(ax1, [-25 22]);

% Build a wavy "master" surface (lower)
[Xm,Ym] = meshgrid(linspace(-5,5,40), linspace(-5,5,40));
Zm = 0.4*sin(0.6*Xm) + 0.3*cos(0.5*Ym);
surf(ax1, Xm, Ym, Zm, 'FaceColor', col_master, 'EdgeColor', 'none', ...
    'FaceAlpha', 0.85);

% Build a "slave" surface (upper) - dome that penetrates the master
[Xs,Ys] = meshgrid(linspace(-3,3,30), linspace(-3,3,30));
Zs = 1.6 - 0.25*(Xs.^2 + Ys.^2);   % dome dipping down into master
surf(ax1, Xs, Ys, Zs, 'FaceColor', col_slave, 'EdgeColor', 'none', ...
    'FaceAlpha', 0.85);

camlight(ax1,'headlight'); lighting(ax1,'gouraud'); material(ax1,'dull');

% Mark the section-view region with a thin red box at y = 0 plane
yPlane = 0;
xBox = [-3 3 3 -3 -3];
zBox = [-0.6 -0.6 2.0 2.0 -0.6];
plot3(ax1, xBox, yPlane*ones(size(xBox)), zBox, 'r-', 'LineWidth', 2);

title(ax1, '(a)  Two surfaces in contact', 'FontSize', fs.title);
xlabel(ax1,'x'); ylabel(ax1,'y'); zlabel(ax1,'z');
set(ax1,'XTickLabel',[],'YTickLabel',[],'ZTickLabel',[]);

% Small annotation pointing to the section plane
text(ax1, 3.3, 0, 1.9, 'section', 'Color','r', ...
    'FontSize', fs.anno, 'FontWeight','bold');

%% ===================== PANEL B: SECTION VIEW ============================
ax2 = subplot(1,3,2);
hold(ax2,'on'); axis(ax2,'equal'); box(ax2,'on');

% Master curve (a smooth wave) at y = 0
xSec = linspace(-5, 5, 300);
zMasterCurve = 0.4*sin(0.6*xSec);

% Slave curve (dome dipping into master)
zSlaveCurve = 1.6 - 0.25*xSec.^2;

% Fill the regions as solid 2D bodies (master below, slave above)
fill(ax2, [xSec, fliplr(xSec)], [zMasterCurve, -2*ones(size(xSec))], ...
    col_master, 'EdgeColor', edgeBlack, 'FaceAlpha', 0.85, 'LineWidth', 0.8);
% slave body: above the slave curve up to z = 3
fill(ax2, [xSec, fliplr(xSec)], [zSlaveCurve, 3*ones(size(xSec))], ...
    col_slave, 'EdgeColor', edgeBlack, 'FaceAlpha', 0.85, 'LineWidth', 0.8);

% Box showing where the zoom is taken from
xZoomLo = -1.6; xZoomHi = 1.6;
zZoomLo = -0.6; zZoomHi = 1.2;
plot(ax2, [xZoomLo xZoomHi xZoomHi xZoomLo xZoomLo], ...
         [zZoomLo zZoomLo zZoomHi zZoomHi zZoomLo], ...
         'r-', 'LineWidth', 2);

% Labels
text(ax2, -4, -1.4, 'primary surface (master)', 'FontSize', fs.anno, ...
    'Color', edgeBlack);
text(ax2, -4,  2.6, 'secondary surface (slave)', 'FontSize', fs.anno, ...
    'Color', edgeBlack);
text(ax2, 1.7, 0.5, 'zoom \rightarrow', 'Color','r', ...
    'FontSize', fs.anno, 'FontWeight','bold');

xlim(ax2, [-5 5]); ylim(ax2, [-2 3]);
title(ax2, '(b)  Section view at penetration', 'FontSize', fs.title);
xlabel(ax2,'x'); ylabel(ax2,'z');
set(ax2,'XTickLabel',[],'YTickLabel',[]);

%% ===================== PANEL C: ZOOMED TRIANGLE-LEVEL ===================
ax3 = subplot(1,3,3);
hold(ax3,'on'); axis(ax3,'equal'); box(ax3,'on');

% Primary surface in the zoom region: nearly horizontal here
xPrim = linspace(-1.6, 1.6, 200);
zPrim = 0.4*sin(0.6*xPrim);
% Fill master body below the primary curve
fill(ax3, [xPrim, fliplr(xPrim)], [zPrim, -0.6*ones(size(xPrim))], ...
    col_master, 'EdgeColor', edgeBlack, 'FaceAlpha', 0.60, 'LineWidth', 1.0);
% Primary surface line on top
plot(ax3, xPrim, zPrim, 'k-', 'LineWidth', 1.8);

% Tolerance band line (dashed, at +tol above the primary surface in local normal)
tol = 0.12;
% Local normal of the primary curve - small slopes here so just offset in z
zTol = zPrim + tol;
plot(ax3, xPrim, zTol, '--', 'Color', col_tol, 'LineWidth', 1.6);

% Now draw several slave triangles, each one demonstrating a different state.
% Each triangle is given by 3 vertices in [x,z].
% State key:
%   'no'  = grey, all vertices above tol band
%   'in'  = bright red, at least one vertex inside band, none below master
%   'pen' = dark red, at least one vertex below master surface
triangles = struct();
triangles(1).V = [-1.4 0.85; -1.15 0.95; -1.25 0.65];   triangles(1).state = 'no';
triangles(2).V = [-0.85 0.55; -0.65 0.45; -0.75 0.18];  triangles(2).state = 'in';
triangles(3).V = [-0.30 0.35; -0.05 0.30; -0.18 -0.05]; triangles(3).state = 'pen';
triangles(4).V = [ 0.25 0.10;  0.55 0.25;  0.40 -0.18]; triangles(4).state = 'pen';
triangles(5).V = [ 0.75 0.55;  0.95 0.30;  1.05 0.55];  triangles(5).state = 'in';
triangles(6).V = [ 1.20 0.90;  1.45 0.85;  1.35 0.55];  triangles(6).state = 'no';

for k = 1:numel(triangles)
    V = triangles(k).V;
    switch triangles(k).state
        case 'no',  c = col_noCont;
        case 'in',  c = col_inCont;
        case 'pen', c = col_pen;
    end
    fill(ax3, V(:,1), V(:,2), c, 'EdgeColor', edgeBlack, ...
        'FaceAlpha', 0.95, 'LineWidth', 1.0);
end

% Pick one "in contact" triangle (#2) and draw the signed-distance arrow d
% from its centroid down to the master surface.
V2 = triangles(2).V;
C2 = mean(V2, 1);
% master z at centroid x
zMasterAtC2 = 0.4*sin(0.6*C2(1));
plot(ax3, [C2(1) C2(1)], [C2(2) zMasterAtC2], 'k:', 'LineWidth', 1.0);
plot(ax3, C2(1), C2(2), 'ko', 'MarkerFaceColor','k', 'MarkerSize', 4);
% Double-headed arrow annotation for d
xArrowPx = C2(1) + 0.06;
text(ax3, xArrowPx, mean([C2(2), zMasterAtC2]), '  d', ...
    'FontSize', fs.anno+1, 'FontWeight','bold');

% Annotate the tolerance band
text(ax3, 1.6, mean([zPrim(end), zTol(end)]) + 0.02, ...
     '  tol', 'Color', col_tol, 'FontSize', fs.anno, 'FontWeight','bold');

% Annotate the master surface
text(ax3, -1.55, -0.45, 'primary surface', 'FontSize', fs.anno-1);

% Legend (manual)
xLeg = -1.6; yLeg = 1.15;
dx = 0.18;
% no contact
fill(ax3, [xLeg xLeg+0.10 xLeg+0.10 xLeg], ...
         [yLeg yLeg yLeg+0.08 yLeg+0.08], col_noCont, 'EdgeColor','k');
text(ax3, xLeg+0.12, yLeg+0.04, 'no contact', 'FontSize', fs.anno-1, 'VerticalAlignment','middle');
% in contact
fill(ax3, [xLeg+0.85 xLeg+0.95 xLeg+0.95 xLeg+0.85], ...
         [yLeg yLeg yLeg+0.08 yLeg+0.08], col_inCont, 'EdgeColor','k');
text(ax3, xLeg+0.97, yLeg+0.04, 'in tol', 'FontSize', fs.anno-1, 'VerticalAlignment','middle');
% penetrating
fill(ax3, [xLeg+1.55 xLeg+1.65 xLeg+1.65 xLeg+1.55], ...
         [yLeg yLeg yLeg+0.08 yLeg+0.08], col_pen, 'EdgeColor','k');
text(ax3, xLeg+1.67, yLeg+0.04, 'penetrating', 'FontSize', fs.anno-1, 'VerticalAlignment','middle');

xlim(ax3, [-1.6 1.6]); ylim(ax3, [-0.6 1.25]);
title(ax3, '(c)  Triangle-level test:  contact if  d \leq tol', 'FontSize', fs.title);
xlabel(ax3,'x'); ylabel(ax3,'z');
set(ax3,'XTickLabel',[],'YTickLabel',[]);

%% ----------- SAVE -----------
exportgraphics(fig, 'diagram_contactAlgorithm.png', ...
    'Resolution', 300, 'BackgroundColor', 'white');

fprintf('Wrote: diagram_contactAlgorithm.png\n');