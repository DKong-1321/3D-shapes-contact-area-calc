% plot_contact_vs_flexion.m
% -------------------------------------------------------------------------
% Reads contact-area-vs-flexion data for multiple specimens (plus a MEAN
% row group) and produces:
%   1. One figure overlaying all specimens + mean
%   2. One figure per specimen
%   3. One figure showing the mean trace only
%
% All plots: circular markers, solid lines, no dotted lines.
% -------------------------------------------------------------------------

clear; clc; close all;

%% ---------------- USER SETTINGS ----------------
csvFile = 'PFcontact_combined_tol1.50mm_20260526_182130.csv';   % change to your filename
outDir  = pwd;                        % where PNGs are saved
markerSize = 5;
lineWidth  = 1.6;

%% ---------------- LOAD ----------------
T = readtable(csvFile);
T.specimen = string(T.specimen);

% Split into per-specimen data and the mean
isMean = T.specimen == "MEAN";
Tspec  = T(~isMean, :);
Tmean  = T( isMean, :);

specimens = unique(Tspec.specimen, 'stable');
nSpec = numel(specimens);

% Pick a clear colour per specimen (distinguishable on poster)
cmap = lines(nSpec);

%% ---------------- FIGURE 1: ALL SPECIMENS + MEAN ----------------
fig = figure('Color','w','Position',[80 80 900 550], ...
    'Name','Contact area vs flexion - all specimens');
hold on; grid on; box on;

for i = 1:nSpec
    Ti = Tspec(Tspec.specimen == specimens(i), :);
    plot(Ti.flexion_deg, Ti.A_mm2, '-o', ...
        'LineWidth', lineWidth, 'MarkerSize', markerSize, ...
        'Color', cmap(i,:), 'MarkerFaceColor', cmap(i,:), ...
        'DisplayName', specimens(i));
end

% Mean trace on top in black
plot(Tmean.flexion_deg, Tmean.A_mm2, '-o', ...
    'LineWidth', 2.2, 'MarkerSize', markerSize, ...
    'Color', 'k', 'MarkerFaceColor', 'k', ...
    'DisplayName', 'Mean');

xlabel('Flexion angle (deg)');
ylabel('Contact area (mm^2)');
title('Patellofemoral contact area vs flexion');
legend('Location','northeast');
exportgraphics(fig, fullfile(outDir,'contact_vs_flexion_all.png'),'Resolution',200);

%% ---------------- FIGURE 2..N: ONE PER SPECIMEN ----------------
for i = 1:nSpec
    Ti = Tspec(Tspec.specimen == specimens(i), :);
    fig = figure('Color','w','Position',[80 80 900 550], ...
        'Name', sprintf('Specimen %s', specimens(i)));
    hold on; grid on; box on;
    plot(Ti.flexion_deg, Ti.A_mm2, '-o', ...
        'LineWidth', lineWidth, 'MarkerSize', markerSize, ...
        'Color', cmap(i,:), 'MarkerFaceColor', cmap(i,:), ...
        'DisplayName', specimens(i));
    xlabel('Flexion angle (deg)');
    ylabel('Contact area (mm^2)');
    title(sprintf('Contact area vs flexion - %s', specimens(i)));
    legend('Location','northeast');
    exportgraphics(fig, ...
        fullfile(outDir, sprintf('contact_vs_flexion_%s.png', specimens(i))), ...
        'Resolution', 200);
end

%% ---------------- FIGURE: MEAN ONLY ----------------
fig = figure('Color','w','Position',[80 80 900 550], 'Name','Mean contact area');
hold on; grid on; box on;
plot(Tmean.flexion_deg, Tmean.A_mm2, '-o', ...
    'LineWidth', 2.2, 'MarkerSize', markerSize, ...
    'Color', 'k', 'MarkerFaceColor', 'k', ...
    'DisplayName', 'Mean across specimens');
xlabel('Flexion angle (deg)');
ylabel('Contact area (mm^2)');
title('Mean patellofemoral contact area vs flexion');
legend('Location','northeast');
exportgraphics(fig, fullfile(outDir,'contact_vs_flexion_mean.png'),'Resolution',200);

fprintf('\nDone. Wrote %d PNGs to %s\n', nSpec + 2, outDir);