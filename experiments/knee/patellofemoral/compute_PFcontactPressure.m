% compute_PFcontactPressure.m
% -------------------------------------------------------------------------
% Post-processing: take the contact-area CSV produced by
% animate_kinematics_live.m, apply a constant applied force, and compute
% the mean contact pressure per frame.
%
%   pressure [MPa] = force [N] / area [mm^2]    (since 1 N/mm^2 = 1 MPa)
%
% Produces:
%   - a 3-panel summary figure (area, pressure, area-vs-pressure)
%   - an updated CSV with the pressure column added
%
% Note this is MEAN contact pressure - it does not resolve the spatial
% pressure distribution within the contact patch (that needs cartilage
% compliance). For the report, state explicitly that this is mean and
% cite this as a known limitation of geometric contact methods.
% -------------------------------------------------------------------------

clear; clc; close all;

%% ============================ SETTINGS ==================================

projectRoot = project_root();
if isempty(projectRoot), projectRoot = pwd; end

% --- applied force (N) ---
appliedForce_N = 225;

% --- input CSV: pick the most recent one in out_PFcontact if not specified ---
inputCsv = '';   % leave empty to auto-pick latest; or set to a specific path

% --- minimum contact area below which pressure is treated as undefined ---
% (avoids the pressure -> infinity blow-up when area is near zero)
minAreaForPressure_mm2 = 1.0;

% --- output ---
outDir = fullfile(projectRoot, 'out_PFcontact', 'pressure');
if ~exist(outDir,'dir'), mkdir(outDir); end

%% ============================ LOCATE INPUT CSV ==========================
if isempty(inputCsv)
    csvFiles = dir(fullfile(projectRoot, 'out_PFcontact', 'PFanim_*_contactArea.csv'));
    assert(~isempty(csvFiles), ...
        'No contact-area CSV found in out_PFcontact. Run animate_kinematics_live.m first.');
    [~, ix] = max([csvFiles.datenum]);
    inputCsv = fullfile(csvFiles(ix).folder, csvFiles(ix).name);
end
fprintf('Reading: %s\n', inputCsv);
T = readtable(inputCsv);

assert(ismember('A_mm2', T.Properties.VariableNames), ...
    'Input CSV must have an A_mm2 column.');
assert(ismember('flexion_deg', T.Properties.VariableNames), ...
    'Input CSV must have a flexion_deg column. Re-run the animation with the updated script first.');

flexion = T.flexion_deg;
A       = T.A_mm2;
nF      = numel(A);
fprintf('  %d frames loaded.\n', nF);

%% ============================ COMPUTE PRESSURE ==========================
pressure_MPa = nan(nF, 1);
valid = A > minAreaForPressure_mm2;
pressure_MPa(valid) = appliedForce_N ./ A(valid);

fprintf('\nApplied force:           %.1f N\n', appliedForce_N);
fprintf('Frames with A >= %.2f mm^2:  %d / %d\n', minAreaForPressure_mm2, nnz(valid), nF);

% Quick stats
A_valid  = A(valid);
P_valid  = pressure_MPa(valid);
if ~isempty(A_valid)
    fprintf('\nContact area  (valid frames): mean %.1f mm^2 | max %.1f mm^2 | min %.1f mm^2\n', ...
        mean(A_valid), max(A_valid), min(A_valid));
    fprintf('Mean pressure (valid frames): mean %.3f MPa | max %.3f MPa | min %.3f MPa\n', ...
        mean(P_valid), max(P_valid), min(P_valid));
end

%% ============================ SAVE UPDATED CSV ==========================
T.pressure_MPa  = pressure_MPa;
T.appliedForceN = repmat(appliedForce_N, nF, 1);

[~, baseName, ~] = fileparts(inputCsv);
stamp = datestr(now,'yyyymmdd_HHMMSS');
outCsv = fullfile(outDir, sprintf('%s_withPressure_%s.csv', baseName, stamp));
writetable(T, outCsv);
fprintf('\nSaved CSV with pressure column: %s\n', outCsv);

%% ============================ FIGURE ====================================
fig = figure('Color','w','Position',[80 60 1500 480], ...
             'Name', sprintf('PF mean pressure  |  F = %.0f N', appliedForce_N));

% --- Panel 1: contact area vs flexion ---
subplot(1,3,1);
plot(flexion, A, '-o', 'LineWidth', 1.4, 'Color', [0.10 0.30 0.85]);
xlabel('Knee flexion (deg)'); ylabel('Contact area (mm^2)');
title('Contact area vs flexion');
grid on; xlim([0 max(flexion)]);

% --- Panel 2: pressure vs flexion ---
subplot(1,3,2);
plot(flexion, pressure_MPa, '-o', 'LineWidth', 1.4, 'Color', [0.85 0.10 0.10]);
xlabel('Knee flexion (deg)'); ylabel('Mean contact pressure (MPa)');
title(sprintf('Mean pressure vs flexion  |  F = %.0f N', appliedForce_N));
grid on; xlim([0 max(flexion)]);
yl = ylim; ylim([0 yl(2)]);

% --- Panel 3: pressure vs area (the hyperbolic relationship) ---
subplot(1,3,3);
scatter(A(valid), pressure_MPa(valid), 30, flexion(valid), 'filled');
xlabel('Contact area (mm^2)'); ylabel('Mean contact pressure (MPa)');
title('Pressure vs area (coloured by flexion)');
cb = colorbar; cb.Label.String = 'Flexion (deg)';
grid on;

% Overlay analytical curve P = F/A for reference
hold on;
A_curve = linspace(minAreaForPressure_mm2, max(A_valid), 200);
plot(A_curve, appliedForce_N ./ A_curve, '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.0);
legend({'Data', sprintf('P = %.0f / A', appliedForce_N)}, 'Location', 'northeast');

% Save figure
outPng = fullfile(outDir, sprintf('%s_pressureSummary_%s.png', baseName, stamp));
exportgraphics(fig, outPng, 'Resolution', 300, 'BackgroundColor','white');
fprintf('Saved figure: %s\n', outPng);

%% ============================ STANDALONE PRESSURE-VS-FLEXION ============
% A clean single-panel version suitable for the report (F17 companion)
fig2 = figure('Color','w','Position',[100 100 900 450], ...
              'Name', sprintf('PF mean pressure vs flexion  |  F = %.0f N', appliedForce_N));
plot(flexion, pressure_MPa, '-o', 'LineWidth', 1.5, 'Color', [0.85 0.10 0.10], ...
     'MarkerFaceColor', [0.85 0.10 0.10], 'MarkerSize', 5);
xlabel('Knee flexion (deg)', 'FontSize', 12);
ylabel('Mean contact pressure (MPa)', 'FontSize', 12);
title(sprintf('Patellofemoral mean contact pressure  |  applied force %.0f N', ...
              appliedForce_N), 'FontSize', 12);
grid on;
xlim([0 max(flexion)]);
yl = ylim; ylim([0 yl(2)]);

outPng2 = fullfile(outDir, sprintf('%s_pressureVsFlexion_%s.png', baseName, stamp));
exportgraphics(fig2, outPng2, 'Resolution', 300, 'BackgroundColor','white');
fprintf('Saved figure: %s\n', outPng2);

fprintf('\nDone.\n');