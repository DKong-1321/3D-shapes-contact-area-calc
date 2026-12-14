% visualise_sphere_into_cube_hemisphere.m
% -------------------------------------------------------------------------
% Visualises a 50 mm sphere (R = 25 mm) pushed into a cube by exactly 25 mm.
% At this depth the sphere centre lies on the cube face, so the penetrating
% portion is a HEMISPHERE and the analytical penetrating surface area is
%       A_hemi = 2*pi*R^2 = 2*pi*25^2 = 3926.99 mm^2.
%
% Uses your pipeline: loadStlMesh, buildBodyStruct, computeContactArea_STS_hybrid.
% -------------------------------------------------------------------------

clear; clc; close all;

%% ===================== USER SETTINGS =====================
cubeFile   = fullfile('model','50mm cube 4 iterations.stl');     % master
sphereFile = fullfile('model','Sphere 50mm diameter 3 it.stl');  % slave

R          = 25.0;    % sphere radius (mm)
penDepth   = 25.0;    % penetration into the cube (mm) -> 25 gives a hemisphere
tol        = 0.20;    % tolerance (mm)
stackAxis  = 3;       % entry axis: 1=X, 2=Y, 3=Z (sphere enters the +axis face)

% colours
cubeColor  = [0.80 0.80 0.85];
penColor   = [0.95 0.45 0.10];   % penetrating surface (orange)
baseColor  = [0.55 0.60 0.70];   % rest of the sphere

%% ===================== LOAD & POSITION =====================
[Fm, Vm] = loadStlMesh(cubeFile,   'cube (master)');
[Fs, Vs] = loadStlMesh(sphereFile, 'sphere (slave)');

% centre the sphere over the cube in-plane
cM = mean(Vm,1);  cS = mean(Vs,1);
shift = cM - cS;  shift(stackAxis) = 0;
Vs = Vs + shift;

% push the sphere into the +stackAxis face by penDepth:
% place the sphere centre at (face - penDepth + R) so the depth below the
% face equals penDepth. With penDepth = R the centre lands on the face.
faceCoord = max(Vm(:,stackAxis));
Vs(:,stackAxis) = Vs(:,stackAxis) - mean(Vs(:,stackAxis)) ...
                  + (faceCoord - penDepth + R);

master = buildBodyStruct(Fm, Vm);
slave  = buildBodyStruct(Fs, Vs);

%% ===================== CONTACT =====================
res    = computeContactArea_STS_hybrid(master, slave, tol);
A_pen  = res.penetrationArea;
penMask = res.penMask;

A_hemi = 2*pi*R^2;
relErr = 100*abs(A_pen - A_hemi)/A_hemi;

fprintf('\n--- Sphere into cube, penetration = %.1f mm ---\n', penDepth);
fprintf('Analytical hemisphere area : %.2f mm^2\n', A_hemi);
fprintf('Algorithm penetration area : %.2f mm^2\n', A_pen);
fprintf('Relative error             : %.2f %%\n', relErr);
fprintf('Penetrating slave triangles: %d / %d\n', nnz(penMask), size(Fs,1));

%% ===================== VISUALISE =====================
figure('Color','w','Name','Sphere into cube (hemisphere)');
ax = gca; hold(ax,'on'); axis(ax,'equal'); axis(ax,'off'); view(ax,3);
title(sprintf('Penetration = %.0f mm   |   A_{pen} = %.1f mm^2   (analytical %.1f mm^2)', ...
              penDepth, A_pen, A_hemi));

% cube, semi-transparent so the inside is visible
patch('Faces',Fm,'Vertices',Vm,'FaceColor',cubeColor,'EdgeColor','none', ...
      'FaceAlpha',0.15,'Parent',ax);

% sphere, penetrating faces highlighted
nF = size(Fs,1);
faceC = repmat(baseColor, nF, 1);
faceC(penMask,:) = repmat(penColor, nnz(penMask), 1);
patch('Faces',Fs,'Vertices',Vs,'FaceVertexCData',faceC,'FaceColor','flat', ...
      'EdgeColor','none','FaceAlpha',0.95,'Parent',ax);

camlight('headlight'); lighting(ax,'gouraud');

h(1)=plot3(nan,nan,nan,'o','MarkerFaceColor',penColor,'MarkerEdgeColor','k');
h(2)=plot3(nan,nan,nan,'o','MarkerFaceColor',baseColor,'MarkerEdgeColor','k');
legend(h,{'penetrating surface (hemisphere)','sphere exterior'}, ...
       'Location','northeastoutside');
hold(ax,'off');