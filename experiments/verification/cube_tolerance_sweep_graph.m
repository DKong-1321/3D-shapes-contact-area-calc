% cube_tolerance_sweep_graph.m
% -------------------------------------------------------------------------
% Sweeps the gap between two cubes (one STL loaded twice, one translated)
% and plots the hybrid tolerance-band contact area vs gap.
% Uses your loadStlMesh, buildBodyStruct, computeContactArea_STS_hybrid.
% -------------------------------------------------------------------------

clear; clc; close all;

%% ===================== USER SETTINGS =====================
cubeFile = fullfile('model', '50mm cube 4 iterations.stl');  % <-- your STL path
tau      = 10.0;          % fixed tolerance (mm)
gapList  = 0:0.25:12;     % surface gap sweep (mm)
axisDir  = 3;             % stacking axis: 1=x, 2=y, 3=z

outPng   = 'tolerance_cube_gap_sweep.png';

%% ===================== LOAD & POSITION =====================
[Fbot, Vbot] = loadStlMesh(cubeFile, 'bottom');   % master (fixed)
[Ftop, Vtop] = loadStlMesh(cubeFile, 'top');      % slave  (translated)

master = buildBodyStruct(Fbot, Vbot);

% Seat the slave so the two facing surfaces just touch (gap = 0 reference):
% shift the slave along axisDir so its min face meets the master's max face.
shift          = zeros(1,3);
shift(axisDir) = max(Vbot(:,axisDir)) - min(Vtop(:,axisDir));
Vtop0          = Vtop + shift;

%% ===================== SWEEP =====================
nG    = numel(gapList);
A_tol = zeros(nG,1);

step = zeros(1,3);
for i = 1:nG
    step(axisDir) = gapList(i);
    slave = buildBodyStruct(Ftop, Vtop0 + step);

    res      = computeContactArea_STS_hybrid(master, slave, tau);
    A_tol(i) = res.contactArea;

    fprintf('gap = %5.2f mm | A = %8.2f mm^2\n', gapList(i), A_tol(i));
end

%% ===================== PLOT =====================
figure('Color','w'); hold on; grid on; box on;
plot(gapList, A_tol, 'o-', 'MarkerSize', 4, 'LineWidth', 1.5, ...
     'Color', [0.11 0.62 0.46], 'MarkerFaceColor', [0.11 0.62 0.46]);
xline(tau, '--', sprintf('\\tau = %.0f mm', tau), ...
      'Color', [0.6 0.24 0.11], 'LineWidth', 1.5, ...
      'LabelOrientation','horizontal');
xlabel('Surface gap between cubes (mm)');
ylabel('Tolerance-band contact area (mm^2)');
title(sprintf('Cube-cube tolerance sweep, \\tau = %.0f mm', tau));

exportgraphics(gcf, outPng, 'Resolution', 300);
fprintf('\nSaved figure: %s\n', outPng);