% main_cube_cube_tol.m
% -------------------------------------------------------------------------
% Cube-on-cube tolerance-band validation.
%
% Two identical cubes are stacked face-to-face with a GAP between the facing
% surfaces. The tolerance is set so the band reaches across the gap, so the
% reported contact area should equal the area of one cube face (the facing
% surface), with NO penetration.
%
% Geometry (units = mm):
%   - Cube side length  L      = 50
%   - Gap between faces  gap    = 1.0   (cubes are 1 mm apart)
%   - Tolerance          tol    = 1.0
%   => analytical contact area  = L^2 = 2500 mm^2 (one full face)
%
% Sign / distance note:
%   The contact test in computeContactArea_STS is d <= tol, where d is the
%   point-to-triangle distance (always >= 0 here, since the cubes do NOT
%   overlap). With gap = tol exactly (1.0 == 1.0) the facing triangles sit
%   right on the band edge, and floating-point rounding can drop some of
%   them. To make the recovery of the full face robust we place the gap a
%   hair inside the band (gap = 0.999) by default. Set EXACT_KNIFE_EDGE =
%   true to test the literal gap = tol = 1.0 case.
% -------------------------------------------------------------------------

clear; clc; close all;

%% ===================== USER SETTINGS =====================
L   = 50.0;     % cube side length (mm)
tol = 10.0;      % tolerance band (mm)

EXACT_KNIFE_EDGE = false;   % true => gap exactly equals tol (1.0)
if EXACT_KNIFE_EDGE
    gap = tol;              % 1.0 : borderline, may drop band-edge triangles
else
    gap = 1.01 * tol;      % just inside the band: robust full-face recovery
end

% Contact options (mirror your other main_*.m scripts)
opts.tol               = tol;
opts.roiExpandFactor   = 1.5;
opts.neighRadiusFactor = 5.0;
opts.maxNeighbours     = 30;
opts.sampleMode        = 'centroid';
opts.sampleThreshold   = 0.5;

%% ===================== BUILD TWO CUBES =====================
% Bottom cube spans z in [0, L]; top cube spans z in [L+gap, 2L+gap].
% Facing surfaces: top of bottom cube (z = L) and bottom of top cube (z = L+gap).

[Fb, Vb] = makeCube(L, [0 0 0]);          % bottom cube, min-corner at origin
[Ft, Vt] = makeCube(L, [0 0 L + gap]);    % top cube, lifted by L + gap

% ---- OR: load your meshed STL instead of the analytical cube ----
% [Fb, Vb] = loadStlMesh(fullfile('model','50mm cube 4 iterations.stl'), 'bottom');
% [Ft, Vt] = loadStlMesh(fullfile('model','50mm cube 4 iterations.stl'), 'top');
% Vb = Vb - min(Vb);                       % seat bottom cube min-corner at origin
% Vt = Vt - min(Vt) + [0 0 L + gap];       % stack top cube with the gap
% -----------------------------------------------------------------

master = buildBodyStruct(Fb, Vb);   % bottom cube = master
slave  = buildBodyStruct(Ft, Vt);   % top cube    = slave

fprintf('Cube side length : %.3f mm\n', L);
fprintf('Gap between faces: %.4f mm\n', gap);
fprintf('Tolerance        : %.4f mm\n', tol);
fprintf('Master (bottom) total area: %.3f mm^2\n', sum(master.triArea));
fprintf('Slave  (top)    total area: %.3f mm^2\n', sum(slave.triArea));

%% ===================== COMPUTE CONTACT =====================
[A_contact, contactMask] = computeContactArea_STS(master, slave, tol, opts);

A_true = L^2;   % one full cube face
relErr = 100 * abs(A_contact - A_true) / A_true;

fprintf('\n--- RESULT ---\n');
fprintf('Analytical contact area (one face) : %.3f mm^2\n', A_true);
fprintf('Algorithm contact area             : %.3f mm^2\n', A_contact);
fprintf('Relative error                     : %.3f %%\n', relErr);
fprintf('Slave triangles in contact         : %d / %d\n', ...
        nnz(contactMask), size(slave.F,1));

%% ===================== VISUALISE =====================
baseColor    = [0.85 0.85 0.85];
contactColor = [0.20 0.80 0.30];   % green = tolerance-band contact

figure('Color','w','Name','Cube-cube tolerance band');
ax = gca; hold(ax,'on'); axis(ax,'equal'); grid(ax,'on');
xlabel(ax,'X (mm)'); ylabel(ax,'Y (mm)'); zlabel(ax,'Z (mm)');
view(ax,3); camlight(ax); lighting(ax,'gouraud');
title(ax, sprintf('Cube-cube | gap = %.3f mm | tol = %.3f mm | A = %.1f mm^2 (%.1f%% of face)', ...
                  gap, tol, A_contact, 100*A_contact/A_true));

% master (bottom) cube, semi-transparent
patch('Faces', master.F, 'Vertices', master.V, ...
      'FaceColor', baseColor, 'EdgeColor', 'none', ...
      'FaceAlpha', 0.30, 'Parent', ax);

% slave (top) cube, contact faces highlighted
nF = size(slave.F,1);
faceColors = repmat(baseColor, nF, 1);
faceColors(contactMask,:) = repmat(contactColor, nnz(contactMask), 1);

patch('Faces', slave.F, 'Vertices', slave.V, ...
      'FaceVertexCData', faceColors, 'FaceColor', 'flat', ...
      'EdgeColor', 'none', 'FaceAlpha', 0.80, 'Parent', ax);

%% ===================== HELPERS =====================
function [F, V] = makeCube(L, originMinCorner)
% Axis-aligned cube of side L with its minimum corner at originMinCorner.
% Returns triangulated faces F (12x3) and vertices V (8x3).
    o = originMinCorner(:).';
    V = [0 0 0;
         L 0 0;
         L L 0;
         0 L 0;
         0 0 L;
         L 0 L;
         L L L;
         0 L L] + o;

    % 12 triangles (2 per face), consistent outward winding not required
    % for the centroid-distance contact test used here.
    F = [1 2 3; 1 3 4;        % bottom (z = 0)
         5 7 6; 5 8 7;        % top    (z = L)
         1 6 2; 1 5 6;        % y = 0
         2 7 3; 2 6 7;        % x = L
         3 8 4; 3 7 8;        % y = L
         4 5 1; 4 8 5];       % x = 0
end