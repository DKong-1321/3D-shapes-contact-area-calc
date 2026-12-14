% meshConvergence_threePairs_combined.m
% -------------------------------------------------------------------------
% Mesh convergence for the three penetration-validation pairs.
%   Figure 1: the three shape pairs at their finest mesh (contact highlighted)
%   Figure 2: per-step % change in penetration area vs mean edge length
%
%   cube-cube      1 mm penetration
%   sphere-sphere  5 mm penetration
%   sphere-cube   25 mm penetration   (hemisphere)
%
% All pairs are sampled at a SHARED list of target mean edge lengths, swept
% coarse -> fine, so the curves start at the same edge length. Each pair is
% calibrated once (Hmax -> mean edge ratio) so cube and sphere land at the
% same mean edge length for each target.
%
% Contact uses computeContactArea_STS_hybrid with tol = 0 (pure penetration).
% Requires: loadStlMesh, buildBodyStruct, computeContactArea_STS_hybrid.
% -------------------------------------------------------------------------

clear; clc; close all;

%% ===================== PATHS =====================
scriptDir = fileparts(mfilename('fullpath'));
if exist(fullfile(scriptDir,'model'),'dir')
    projectRoot = scriptDir;
else
    projectRoot = fileparts(scriptDir);
end
modelDir = fullfile(projectRoot,'model');
figDir   = scriptDir;

cubeStl   = fullfile(modelDir,'50mm cube 4 iterations.stl');
sphereStl = fullfile(modelDir,'50mm diameter sphere.stl');

%% ===================== PAIRS =====================
pairs = struct( ...
    'name',      {'cube-cube',  'sphere-sphere', 'sphere-cube'}, ...
    'masterStl', {cubeStl,      sphereStl,       cubeStl}, ...
    'slaveStl',  {cubeStl,      sphereStl,       sphereStl}, ...
    'penDepth',  {1.0,          5.0,             25.0}, ...
    'colour',    {[0.21 0.54 0.87], [0.11 0.62 0.46], [0.85 0.40 0.13]} );

%% ===================== SETTINGS =====================
opts = struct();
opts.tol = 0.0;          % pure penetration area
opts.sampleThreshold   = 0.5;
opts.neighRadiusFactor = 5.0;
opts.maxNeighbours     = 30;
opts.roiExpandFactor   = 1.5;

% SHARED target mean edge lengths (mm), coarse -> fine. Same for all pairs.
targetEdges = [10 5 4 3 2 1 0.5];

HmaxCalib    = 3.0;      % Hmax used once per pair to calibrate the edge ratio
errThreshPct = 5;        % drawn as a reference line only

penColor  = [0.95 0.45 0.10];   % penetrating triangles (orange)
slaveBase = [0.55 0.60 0.75];   % rest of slave
masterCol = [0.80 0.80 0.85];   % master

%% ===================== RUN ALL PAIRS =====================
R = struct('name',{},'meanEdge',{},'area',{}, ...
           'mF',{},'mV',{},'sF',{},'sV',{},'penMask',{});

for p = 1:numel(pairs)
    pr = pairs(p);
    fprintf('\n===== %s (penetration %.1f mm) =====\n', pr.name, pr.penDepth);

    [Fm, Vm] = loadStlMesh(pr.masterStl, [pr.name '-master']);
    master   = buildBodyStruct(Fm, Vm);

    % --- calibrate Hmax -> mean edge length for this slave geometry ---
    [Fc, Vc] = meshSlave(pr.slaveStl, HmaxCalib);
    ratio = meshMeanEdge(Fc, Vc) / HmaxCalib;        % meanEdge ~ ratio * Hmax
    fprintf('  calibration ratio (meanEdge/Hmax) = %.3f\n', ratio);

    nL = numel(targetEdges);
    meanEdge = nan(nL,1);
    area     = nan(nL,1);

    for k = 1:nL
        Hmax = targetEdges(k) / ratio;               % hit shared target edge
        [F_s, V_s] = meshSlave(pr.slaveStl, Hmax);
        V_s = placeMeshOnTopOfMaster(master.V, V_s, -pr.penDepth);

        slave = buildBodyStruct(F_s, V_s);
        res   = computeContactArea_STS_hybrid_1(master, slave, opts.tol, opts);

        meanEdge(k) = meshMeanEdge(F_s, V_s);
        area(k)     = res.penetrationArea;

        fprintf('  target %.2f mm | meanEdge=%.3f mm | A=%.2f mm^2\n', ...
                targetEdges(k), meanEdge(k), area(k));

        if k == nL   % keep the finest mesh for the shape figure
            R(p).sF = F_s;  R(p).sV = V_s;  R(p).penMask = res.penMask;
        end
    end

    R(p).name = pr.name;  R(p).meanEdge = meanEdge;  R(p).area = area;
    R(p).mF = master.F;   R(p).mV = master.V;
end

%% ===================== FIGURE 1: THE THREE SHAPES =====================
figure('Color','w','Name','Validation pairs'); 
tl = tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
for p = 1:numel(pairs)
    nexttile; hold on; axis equal off; view(3);
    patch('Faces',R(p).mF,'Vertices',R(p).mV,'FaceColor',masterCol, ...
          'EdgeColor','none','FaceAlpha',0.15);
    nF = size(R(p).sF,1);
    fc = repmat(slaveBase,nF,1);
    fc(R(p).penMask,:) = repmat(penColor,nnz(R(p).penMask),1);
    patch('Faces',R(p).sF,'Vertices',R(p).sV,'FaceVertexCData',fc, ...
          'FaceColor','flat','EdgeColor','none','FaceAlpha',0.95);
    camlight headlight; lighting gouraud;
    title(pairs(p).name);
end
title(tl,'Validation pairs at finest mesh (penetration highlighted)');
exportgraphics(gcf, fullfile(figDir,'meshConvergence_shapes.png'), 'Resolution', 300);

%% ===================== FIGURE 2: CONVERGENCE (% change) =====================
figure('Color','w','Name','Mesh convergence (three pairs)');
ax = gca; hold(ax,'on'); grid on; box on;

leg = {};
for p = 1:numel(pairs)
    c = pairs(p).colour;
    a = R(p).area;  e = R(p).meanEdge;
    dA = 100 * abs(diff(a)) ./ max(eps, abs(a(1:end-1)));   % length nL-1
    eW = e(2:end);
    plot(eW, dA, '-o', 'Color', c, ...
         'MarkerFaceColor', c, 'MarkerSize', 4, 'LineWidth', 1.5);
    leg{end+1} = pairs(p).name; %#ok<SAGROW>
end

yline(errThreshPct, '--', sprintf('%g%% threshold', errThreshPct), ...
      'Color',[0.4 0.4 0.4], 'HandleVisibility','off');

set(ax,'XDir','reverse');                 % coarse left -> fine right
ax.YAxis.Exponent = 0;                    % plain numbers, no 10^n
ytickformat(ax,'%g');
xlabel('Mean edge length of slave mesh (mm)');
ylabel('\Delta contact area vs previous level (%)');
title('Mesh convergence for the three validation pairs');
legend(leg, 'Location','best');

exportgraphics(gcf, fullfile(figDir,'meshConvergence_threePairs_deltaArea.png'), ...
               'Resolution', 300);
fprintf('\nSaved figures: meshConvergence_shapes.png, meshConvergence_threePairs_deltaArea.png\n');

%% ===================== HELPERS =====================
function [F,V] = meshSlave(stlPath, Hmax)
    model = femodel(Geometry=stlPath);
    model = generateMesh(model, "Hmax", Hmax, "GeometricOrder", "linear");
    msh   = model.Geometry.Mesh;
    TR    = triangulation(msh.Elements', msh.Nodes');
    [F,V] = freeBoundary(TR);
    [F,V] = patchCleanUnused(F,V);
end

function [F2,V2] = patchCleanUnused(F,V)
    used = unique(F(:));
    map  = zeros(max(used),1);
    map(used) = 1:numel(used);
    V2 = V(used,:);
    F2 = map(F);
end

function e = meshMeanEdge(F,V)
    E = [F(:,[1 2]); F(:,[2 3]); F(:,[3 1])];
    E = unique(sort(E,2),'rows');
    d = V(E(:,1),:) - V(E(:,2),:);
    e = mean(sqrt(sum(d.^2,2)));
end

function V_slave2 = placeMeshOnTopOfMaster(V_master, V_slave, zGap)
    mnM = min(V_master,[],1); mxM = max(V_master,[],1);
    mnS = min(V_slave ,[],1); mxS = max(V_slave ,[],1);
    cM = 0.5*(mnM + mxM);  cS = 0.5*(mnS + mxS);
    dx = cM(1) - cS(1);  dy = cM(2) - cS(2);  dz = mxM(3) - mnS(3) + zGap;
    V_slave2 = V_slave + [dx dy dz];
end