% Meshconvergence_patellafemur.m
% -------------------------------------------------------------------------
% Mesh convergence study on the rig STLs used for the digitisation and
% optical-tracking error analysis.
%
% Setup:
%   * Master (fixed) = Femur_Bottom_finalfinal.stl
%       rotated 180 deg about X so cavity faces up.
%   * Slave  (refined) = Tibia_Top_Final.STL
%       rotated 90 deg about X so contact face is down.
%   * Placement:
%       1. Bounding-box stack: slave bottom on master top.
%       2. Centre laterally.
%       3. Z-axis offset sweep: push slave down until contact algorithm
%          reports A > zSweep_minArea. That's the FIRST CONTACT offset.
%       4. Push slave further down by penetrationDepth_mm. That's the
%          configuration used for the convergence study.
%   * Contact area = SUM OF FACE AREAS OF THE RED TRIANGLES (the ones in
%     the contact mask). What you see is what you get.
%   * tol = 1.4 mm (matches the final tracking-error analysis).
%
% Refinement: slave-only mesh-zone refinement on contact triangles +
% 1-ring expansion. Stop when |dA%| < 5% for 3 consecutive levels.
%
% Analytical reference: 2880 mm^2.
%
% All figures docked into a single tabbed window.
% -------------------------------------------------------------------------

clear; clc; close all;

%% =========================== USER SETTINGS ============================
projectRoot = project_root();
if isempty(projectRoot), projectRoot = pwd; end

masterStl  = 'Femur_Bottom_finalfinal.stl';
slaveStl   = 'Tibia_Top_Final.STL';

% Rotations applied immediately after loading
masterRotAxis_deg = struct('x', 180, 'y', 0, 'z', 0);
slaveRotAxis_deg  = struct('x',  90, 'y', 0, 'z', 0);

contactFcn        = @computeContactArea_STS_hybrid;
tol               = 1.5;             % mm
analyticalArea    = 2880;            % mm^2

% Z-axis offset sweep settings (locates first contact)
zSweep_step_mm    = 0.5;
zSweep_max_mm     = 60;
zSweep_minArea    = 1.0;            % mm^2: minimum area to count as "in contact"

% Penetration depth applied on top of the first-contact offset
penetrationDepth_mm = 0.0;          % mm of slave-into-master overlap

% Convergence settings
maxLevels   = 12;
convTolPct  = 10;
convConsec  = 3;
minLevels   = 2;
expandRings = 1;

% Dock all figures
set(0, 'DefaultFigureWindowStyle', 'docked');

% Visuals
opts.viewAzEl     = [30 20];
opts.masterColor  = [0.55 0.70 0.85];
opts.slaveColor   = [0.85 0.70 0.55];
opts.contactColor = [1.0  0.20 0.20];
opts.refinedEdge  = [0.10 0.30 0.10];

outDir = projectRoot;

%% =============================== LOAD =================================
fprintf('\n=== Mesh convergence on rig STLs (tol=%.2f mm, penetration=%.2f mm) ===\n', ...
    tol, penetrationDepth_mm);

masterPath = fullfile(projectRoot, 'model', masterStl);
if exist(masterPath,'file')~=2
    masterPath = fullfile(projectRoot, masterStl);
end
slavePath  = fullfile(projectRoot, 'model', slaveStl);
if exist(slavePath,'file')~=2
    slavePath  = fullfile(projectRoot, slaveStl);
end
assert(exist(masterPath,'file')==2, 'Master STL not found: %s', masterPath);
assert(exist(slavePath,'file')==2,  'Slave STL not found:  %s', slavePath);

m_mas = stlread(masterPath); F_mas = m_mas.ConnectivityList; V_mas = m_mas.Points;
m_slv = stlread(slavePath);  F_slv = m_slv.ConnectivityList; V_slv = m_slv.Points;
fprintf('Master loaded: %d verts, %d faces  (%s)\n', size(V_mas,1), size(F_mas,1), masterStl);
fprintf('Slave loaded:  %d verts, %d faces  (%s)\n', size(V_slv,1), size(F_slv,1), slaveStl);

%% =================== APPLY ROTATIONS ==================================
fprintf('\nApplying rotations:\n');
fprintf('  Master: x=%.0f, y=%.0f, z=%.0f deg\n', ...
    masterRotAxis_deg.x, masterRotAxis_deg.y, masterRotAxis_deg.z);
fprintf('  Slave:  x=%.0f, y=%.0f, z=%.0f deg\n', ...
    slaveRotAxis_deg.x, slaveRotAxis_deg.y, slaveRotAxis_deg.z);

V_mas = rotateAboutCentroid(V_mas, masterRotAxis_deg);
V_slv = rotateAboutCentroid(V_slv, slaveRotAxis_deg);

fprintf('After rotation:\n');
fprintf('  Master Z range: [%.2f, %.2f]\n', min(V_mas(:,3)), max(V_mas(:,3)));
fprintf('  Slave  Z range: [%.2f, %.2f]\n', min(V_slv(:,3)), max(V_slv(:,3)));

%% =================== INITIAL XY/Z PLACEMENT ===========================
% Stack slave on master using bounding-box Z, centre laterally.
masterTop      = max(V_mas(:,3));
slaveBotShift  = masterTop - min(V_slv(:,3));
V_slv(:,3)     = V_slv(:,3) + slaveBotShift;

xy_centre_mas = mean([min(V_mas(:,1:2)); max(V_mas(:,1:2))], 1);
xy_centre_slv = mean([min(V_slv(:,1:2)); max(V_slv(:,1:2))], 1);
V_slv(:,1) = V_slv(:,1) + (xy_centre_mas(1) - xy_centre_slv(1));
V_slv(:,2) = V_slv(:,2) + (xy_centre_mas(2) - xy_centre_slv(2));

fprintf('\nInitial placement (bounding-box stack):\n');
fprintf('  Master top z = %.3f, Slave bottom z = %.3f, gap = %.3f mm\n', ...
    masterTop, min(V_slv(:,3)), min(V_slv(:,3)) - masterTop);

%% =================== Z-AXIS OFFSET SWEEP ==============================
% Push slave down in Z until contact is detected.
fprintf('\nZ-axis offset sweep (looking for first non-trivial contact)...\n');

masterBody_sweep = buildBodyStruct(F_mas, V_mas);

firstContactOffset_mm = NaN;
sweepRecord = nan(round(zSweep_max_mm / zSweep_step_mm) + 1, 2);
sweepIdx    = 0;

V_slv_init = V_slv;
for dz = 0 : zSweep_step_mm : zSweep_max_mm
    V_test = V_slv_init;
    V_test(:,3) = V_test(:,3) - dz;

    slaveBody = buildBodyStruct(F_slv, V_test);
    try
        res = contactFcn(masterBody_sweep, slaveBody, tol);
        A_test = res.contactArea;
    catch
        try
            res = contactFcn(masterBody_sweep, slaveBody, struct('tol', tol));
            A_test = res.contactArea;
        catch
            A_test = NaN;
        end
    end

    sweepIdx = sweepIdx + 1;
    sweepRecord(sweepIdx,:) = [dz, A_test];
    fprintf('  dz = %5.2f mm -> A = %.2f mm^2\n', dz, A_test);

    if ~isnan(A_test) && A_test >= zSweep_minArea
        firstContactOffset_mm = dz;
        break;
    end
end

sweepRecord = sweepRecord(1:sweepIdx, :);

if isnan(firstContactOffset_mm)
    error(['Z-axis offset sweep did not find contact after pushing slave down by %.1f mm. ' ...
           'Check rotations / lateral alignment.'], zSweep_max_mm);
end

% Apply first-contact offset + additional penetration
totalOffset_mm = firstContactOffset_mm + penetrationDepth_mm;
V_slv(:,3) = V_slv(:,3) - totalOffset_mm;

fprintf('\nOffsets applied:\n');
fprintf('  First-contact offset = %.2f mm\n', firstContactOffset_mm);
fprintf('  Penetration depth    = %.2f mm\n', penetrationDepth_mm);
fprintf('  Total slave Z shift  = %.2f mm (downward)\n', totalOffset_mm);
fprintf('Final placement:\n');
fprintf('  Master top z      = %.3f\n', masterTop);
fprintf('  Slave bottom z    = %.3f\n', min(V_slv(:,3)));
fprintf('  Vertical overlap  = %.3f mm  (negative = slave penetrates master)\n', ...
    min(V_slv(:,3)) - masterTop);

% Save sweep diagnostic plot
fig = figure('Color','w','Position',[80 80 900 400], 'Name','Z-offset sweep');
plot(sweepRecord(:,1), sweepRecord(:,2), '-o', 'LineWidth', 1.8);
hold on; grid on;
xline(firstContactOffset_mm, 'r--', 'LineWidth', 1.4, ...
    'Label', sprintf('first contact at %.2f mm', firstContactOffset_mm));
xline(totalOffset_mm, 'g--', 'LineWidth', 1.4, ...
    'Label', sprintf('total used = %.2f mm', totalOffset_mm));
yline(zSweep_minArea, 'k:', 'LineWidth', 1.0, ...
    'Label', sprintf('threshold = %.1f mm^2', zSweep_minArea));
xlabel('Z offset applied to slave (mm, downward)');
ylabel('Contact area (mm^2)');
title('Z-axis offset sweep + penetration depth');
exportgraphics(fig, fullfile(outDir, 'meshconvergence_rig_zSweep.png'), 'Resolution', 200);

%% =================== ITERATIVE CONVERGENCE ============================
masterBody = buildBodyStruct(F_mas, V_mas);

A_levels    = nan(1, maxLevels);    % HONEST area (sum of red triangle areas)
A_alg       = nan(1, maxLevels);    % what the algorithm originally returned
Nf_levels   = nan(1, maxLevels);
dA_levels   = nan(1, maxLevels);
meanEdge    = nan(1, maxLevels);
meanEdgeAll = nan(1, maxLevels);
nMask       = nan(1, maxLevels);

belowCount = 0;
A_prev     = NaN;
levelsRun  = 0;

for k = 1:maxLevels
    levelsRun = k;
    slaveBody = buildBodyStruct(F_slv, V_slv);

    try
        res = contactFcn(masterBody, slaveBody, tol);
    catch
        try
            res = contactFcn(masterBody, slaveBody, struct('tol', tol));
        catch ME
            warning('Contact failed at level %d: %s', k, ME.message);
            break;
        end
    end

    A_alg(k)     = res.contactArea;
    contactMask  = res.contactMask;
    if isempty(contactMask) || numel(contactMask) ~= size(F_slv,1)
        contactMask = false(size(F_slv,1), 1);
    end
    contactMask = logical(contactMask(:));

    % HONEST AREA: sum of face areas of red triangles
    faceAreas = triFaceAreas(F_slv, V_slv);
    A_levels(k)  = sum(faceAreas(contactMask));
    Nf_levels(k) = size(F_slv, 1);
    nMask(k)     = nnz(contactMask);

    if any(contactMask)
        meanEdge(k) = meanEdgeLength(F_slv(contactMask, :), V_slv);
    end
    meanEdgeAll(k) = meanEdgeLength(F_slv, V_slv);

    if ~isnan(A_prev) && A_prev > 1e-9
        dA_levels(k) = 100 * abs(A_levels(k) - A_prev) / A_prev;
    end
    A_prev = A_levels(k);

    fprintf('  Level %2d: faces=%6d  contact=%5d  mean-edge=%.3f  A_red=%8.2f  A_alg=%8.2f  dA%%=%.2f\n', ...
        k, Nf_levels(k), nMask(k), meanEdge(k), A_levels(k), A_alg(k), dA_levels(k));

    plotZoning(F_slv, V_slv, contactMask, F_mas, V_mas, k, ...
        A_levels(k), tol, opts, ...
        fullfile(outDir, sprintf('meshconvergence_rig_zoning_level%02d.png', k)));

    if k >= minLevels && ~isnan(dA_levels(k)) && dA_levels(k) < convTolPct
        belowCount = belowCount + 1;
    else
        belowCount = 0;
    end
    if belowCount >= convConsec
        fprintf('  Converged: |dA%%| < %.1f%% for %d consecutive levels.\n', ...
            convTolPct, convConsec);
        break;
    end
    if k == maxLevels
        fprintf('  Reached maxLevels (%d) without meeting convergence criterion.\n', maxLevels);
        break;
    end

    refineMask = contactMask;
    for r = 1:expandRings
        refineMask = expandOneRing(F_slv, refineMask);
    end
    if ~any(refineMask)
        fprintf('  No triangles in refinement zone; stopping.\n');
        break;
    end

    [F_slv, V_slv] = refineMarkedMidpoint(F_slv, V_slv, refineMask);
end

% Trim arrays
A_levels    = A_levels(1:levelsRun);
A_alg       = A_alg(1:levelsRun);
Nf_levels   = Nf_levels(1:levelsRun);
dA_levels   = dA_levels(1:levelsRun);
meanEdge    = meanEdge(1:levelsRun);
meanEdgeAll = meanEdgeAll(1:levelsRun);
nMask       = nMask(1:levelsRun);

%% =================== SUMMARY CSV ======================================
levels         = (1:levelsRun)';
pct_of_true    = 100 * A_levels(:) / analyticalArea;
pct_diff_true  = 100 * (A_levels(:) - analyticalArea) / analyticalArea;

T = table(levels, Nf_levels(:), nMask(:), meanEdge(:), meanEdgeAll(:), ...
    A_levels(:), A_alg(:), dA_levels(:), pct_of_true, pct_diff_true, ...
    'VariableNames', {'level','n_faces','n_contact_faces', ...
    'mean_edge_contact_mm','mean_edge_all_mm', ...
    'A_red_mm2','A_alg_mm2','dA_pct_vs_prev', ...
    'pct_of_analytical','pct_diff_from_analytical'});

csvFile = fullfile(outDir, 'meshconvergence_rig_summary.csv');
writetable(T, csvFile);
fprintf('\nWrote: %s\n', csvFile);
disp(T);

%% =================== CONVERGENCE PLOTS ================================
fig = figure('Color','w','Position',[80 80 900 550], 'Name','Convergence curve');
hold on; grid on; box on;
plot(meanEdge, A_levels, '-o', 'LineWidth', 1.8, 'MarkerSize', 8, ...
    'MarkerFaceColor', 'b', 'Color', 'b', 'DisplayName', 'A from red faces (honest)');
plot(meanEdge, A_alg, '-s', 'LineWidth', 1.2, 'MarkerSize', 6, ...
    'MarkerFaceColor', [0.5 0.5 0.5], 'Color', [0.5 0.5 0.5], ...
    'DisplayName', 'A from algorithm (reference)');
set(gca, 'XDir', 'reverse', 'XScale', 'log');
xlabel('Mean edge length of contact triangles (mm) [log scale, finer to right]');
ylabel('Contact area (mm^2)');
title(sprintf('Mesh convergence | rig STLs | tol=%.2f mm, penetration=%.2f mm', ...
    tol, penetrationDepth_mm));
legend('Location','best');
exportgraphics(fig, fullfile(outDir, 'meshconvergence_rig_curve.png'), 'Resolution', 200);

fig = figure('Color','w','Position',[80 80 900 550], 'Name','Convergence rate');
hold on; grid on; box on;
plot(meanEdge, dA_levels, '-o', 'LineWidth', 1.8, 'MarkerSize', 8, ...
    'MarkerFaceColor', [0.85 0.35 0.10], 'Color', [0.85 0.35 0.10], ...
    'DisplayName', 'change in contact area between levels');
yline(convTolPct, 'k--', 'LineWidth', 1.0, ...
    'DisplayName', sprintf('%.0f%% threshold', convTolPct));
set(gca, 'XDir', 'reverse', 'XScale', 'log');
xlabel('Mean edge length of contact triangles (mm) [log scale, finer to right]');
ylabel('|dA| % vs previous level');
title('Mesh convergence rate (A from red faces)');
legend('Location','best');
exportgraphics(fig, fullfile(outDir, 'meshconvergence_rig_dApct.png'), 'Resolution', 200);

fig = figure('Color','w','Position',[80 80 900 550], 'Name','% of analytical');
hold on; grid on; box on;
plot(levels, pct_of_true, '-o', 'LineWidth', 1.8, 'MarkerSize', 8, ...
    'MarkerFaceColor', [0.15 0.55 0.25], 'Color', [0.15 0.55 0.25], ...
    'DisplayName', 'contact area as % of analytical');
xlabel('Refinement level');
ylabel('% of analytical contact area (A from red faces)');
title(sprintf('Convergence to analytical (%.0f mm^2)', analyticalArea));
legend('Location','best');
exportgraphics(fig, fullfile(outDir, 'meshconvergence_rig_pctOfTrue.png'), 'Resolution', 200);

fprintf('\nFinal level result:\n');
fprintf('  Penetration depth      = %.2f mm\n', penetrationDepth_mm);
fprintf('  A from red triangles   = %.2f mm^2 (%.2f%% of analytical, diff = %+.2f%%)\n', ...
    A_levels(end), pct_of_true(end), pct_diff_true(end));
fprintf('  A from algorithm       = %.2f mm^2\n', A_alg(end));
fprintf('  Mean contact edge length = %.3f mm\n', meanEdge(end));
fprintf('  Faces in slave mesh    = %d\n', Nf_levels(end));
fprintf('\nDone. Figures docked into the MATLAB figure container.\n');


%% =========================================================================
%% HELPERS
%% =========================================================================
function V_out = rotateAboutCentroid(V, axesDeg)
    c = mean(V, 1);
    V_c = V - c;
    rx = deg2rad(axesDeg.x);
    ry = deg2rad(axesDeg.y);
    rz = deg2rad(axesDeg.z);
    Rx = [1 0 0; 0 cos(rx) -sin(rx); 0 sin(rx) cos(rx)];
    Ry = [cos(ry) 0 sin(ry); 0 1 0; -sin(ry) 0 cos(ry)];
    Rz = [cos(rz) -sin(rz) 0; sin(rz) cos(rz) 0; 0 0 1];
    R = Rz * Ry * Rx;
    V_out = (V_c * R.') + c;
end

function A = triFaceAreas(F, V)
    p1 = V(F(:,1), :);
    p2 = V(F(:,2), :);
    p3 = V(F(:,3), :);
    A = 0.5 * vecnorm(cross(p2 - p1, p3 - p1, 2), 2, 2);
end

function L = meanEdgeLength(F, V)
    if isempty(F), L = NaN; return; end
    e1 = vecnorm(V(F(:,2),:) - V(F(:,1),:), 2, 2);
    e2 = vecnorm(V(F(:,3),:) - V(F(:,2),:), 2, 2);
    e3 = vecnorm(V(F(:,1),:) - V(F(:,3),:), 2, 2);
    L = mean([e1; e2; e3]);
end

function mask_out = expandOneRing(F, mask_in)
    if ~any(mask_in)
        mask_out = mask_in; return;
    end
    vertsInMask = unique(F(mask_in, :));
    isVertInMask = false(max(F(:)), 1);
    isVertInMask(vertsInMask) = true;
    touchesMaskVert = any(isVertInMask(F), 2);
    mask_out = mask_in | touchesMaskVert;
end

function [F2, V2] = refineMarkedMidpoint(F, V, mask)
    if ~any(mask)
        F2 = F; V2 = V; return;
    end
    V2 = V;
    edgeMap = containers.Map('KeyType','char','ValueType','int32');
    F_keep      = F(~mask, :);
    F_to_refine = F(mask,  :);
    Fnew = zeros(4 * size(F_to_refine,1), 3);
    o = 0;
    for i = 1:size(F_to_refine,1)
        a = F_to_refine(i,1);
        b = F_to_refine(i,2);
        c = F_to_refine(i,3);
        m_ab = midVert(a, b);
        m_bc = midVert(b, c);
        m_ca = midVert(c, a);
        o = o+1; Fnew(o,:) = [a,    m_ab, m_ca];
        o = o+1; Fnew(o,:) = [m_ab, b,    m_bc];
        o = o+1; Fnew(o,:) = [m_ca, m_bc, c   ];
        o = o+1; Fnew(o,:) = [m_ab, m_bc, m_ca];
    end
    F2 = [F_keep; Fnew(1:o,:)];

    function idx = midVert(i1, i2)
        key = sprintf('%d_%d', min(i1,i2), max(i1,i2));
        if isKey(edgeMap, key)
            idx = edgeMap(key);
        else
            V2(end+1, :) = 0.5 * (V2(i1,:) + V2(i2,:));
            idx = size(V2, 1);
            edgeMap(key) = int32(idx);
        end
    end
end

function plotZoning(F_slv, V_slv, contactMask, F_mas, V_mas, level, A, tol, opts, outPng)
    fig = figure('Color','w','Position',[60 60 1100 700], ...
        'Name', sprintf('Level %d', level));
    hold on; grid on; axis equal; view(opts.viewAzEl);
    xlabel('X (mm)'); ylabel('Y (mm)'); zlabel('Z (mm)');
    patch('Faces', F_mas, 'Vertices', V_mas, ...
        'FaceColor', opts.masterColor, 'EdgeColor', 'none', ...
        'FaceAlpha', 0.30);
    patch('Faces', F_slv, 'Vertices', V_slv, ...
        'FaceColor', opts.slaveColor, 'EdgeColor', opts.refinedEdge, ...
        'FaceAlpha', 0.55, 'LineWidth', 0.3);
    if any(contactMask)
        patch('Faces', F_slv(contactMask, :), 'Vertices', V_slv, ...
            'FaceColor', opts.contactColor, 'EdgeColor', 'k', ...
            'FaceAlpha', 0.90, 'LineWidth', 0.4);
    end
    camlight; lighting gouraud;
    title(sprintf(['Level %d  |  %d faces (%d contact)  |  ' ...
                   'A_{red} = %.2f mm^2  |  tol = %.2f mm'], ...
                  level, size(F_slv,1), nnz(contactMask), A, tol));
    drawnow;
    exportgraphics(fig, outPng, 'Resolution', 180);
end