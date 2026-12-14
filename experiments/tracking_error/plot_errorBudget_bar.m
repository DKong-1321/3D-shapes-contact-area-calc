% plot_errorBudget_bar.m
% -------------------------------------------------------------------------
% POSTER FIGURE: Combined error budget bar chart.
%
% Reads digitisation and tracking error data from the two summary XLSX
% files (run 1 excluded versions), recomputes the combined uncertainty
% via quadrature (RSS), and produces a three-bar chart suitable for the
% poster's error section.
%
% Sources:
%   digitisation_error_excludeRun1.xlsx  : Summary sheet -> contact_std_mm2, contact_mean_mm2
%   optical_tracking_error_excludeRun1.xlsx : Summary sheet -> per-condition
%     sigma_within_mm2 and mean_A_mm2. The tracking sigma is RMS-pooled
%     across the 4 motion conditions.
%
% Output:
%   errorBudget_bar.png (high-DPI, poster-ready)
%   errorBudget_summary.csv (numbers used in the chart)
% -------------------------------------------------------------------------

clear; clc; close all;

%% =========================== USER SETTINGS ============================
projectRoot = project_root();
if isempty(projectRoot), projectRoot = pwd; end

digitFile    = fullfile(projectRoot, 'digitisation_error_excludeRun1.xlsx');
trackingFile = fullfile(projectRoot, 'optical_tracking_error_excludeRun1.xlsx');

% Acceptance band (Gu & Pandy 2020)
acceptanceBandPct = 15;

% Confidence interval scaling (1.96 = 95% CI assuming normal-ish distribution)
ciScale = 1.96;

% Output
outPng = fullfile(projectRoot, 'errorBudget_bar.png');
outCsv = fullfile(projectRoot, 'errorBudget_summary.csv');

% Poster typography (matches your other poster figures)
fontTitle  = 30;
fontLabel  = 28;
fontTick   = 24;
fontLegend = 22;
fontBarVal = 24;   % value labels on top of bars
fontAccept = 20;   % "Gu & Pandy ±15%" label
barWidth   = 0.65;
barEdgeW   = 1.5;

% Colours
colDigit    = [0.30 0.55 0.85];  % blue
colTracking = [0.85 0.55 0.30];  % orange
colCombined = [0.10 0.10 0.10];  % black (headline)
colBand     = [0.85 0.10 0.10];  % red for ±15% band line

%% ====================== READ DIGITISATION =============================
fprintf('=== Reading digitisation Summary ===\n');
assert(exist(digitFile,'file')==2, 'Missing %s', digitFile);
digT = readtable(digitFile, 'Sheet', 'Summary');

% Pull the two fields we need
A_digit_mean = digT.contact_mean_mm2(1);
A_digit_std  = digT.contact_std_mm2(1);
digit_CI95_pct = 100 * ciScale * A_digit_std / A_digit_mean;
fprintf('  digit: mean = %.2f mm^2,  std = %.2f mm^2,  CI95 = %.2f%%\n', ...
    A_digit_mean, A_digit_std, digit_CI95_pct);

%% ====================== READ TRACKING ==================================
fprintf('\n=== Reading tracking Summary ===\n');
assert(exist(trackingFile,'file')==2, 'Missing %s', trackingFile);
trackT = readtable(trackingFile, 'Sheet', 'Summary');

% RMS-pool the per-condition sigma_within across the 4 motion conditions
% (Static, forward_backwards, side_to_side, up_down), and take the mean of
% the per-condition means to normalise into %.
sigma_per_cond = trackT.sigma_within_mm2;
mean_per_cond  = trackT.mean_A_mm2;
A_track_std    = sqrt(mean(sigma_per_cond.^2));
A_track_mean   = mean(mean_per_cond);
track_CI95_pct = 100 * ciScale * A_track_std / A_track_mean;
fprintf('  per-condition sigma_within: %s\n', mat2str(sigma_per_cond.',3));
fprintf('  RMS-pooled sigma           = %.2f mm^2\n', A_track_std);
fprintf('  mean of per-condition mean = %.2f mm^2\n', A_track_mean);
fprintf('  tracking CI95              = %.2f%%\n', track_CI95_pct);

%% ====================== COMBINE (QUADRATURE) ===========================
% Combine the two independent sigmas in quadrature (NIST TN 1297, ISO GUM).
% Use the *mean of the two source means* as the normalising denominator
% so neither source dominates the percent conversion.
combo_std  = sqrt(A_digit_std^2 + A_track_std^2);
combo_mean = mean([A_digit_mean, A_track_mean]);
combo_CI95_pct = 100 * ciScale * combo_std / combo_mean;
fprintf('\n=== Combined (quadrature) ===\n');
fprintf('  combined std  = %.2f mm^2\n', combo_std);
fprintf('  combined mean = %.2f mm^2\n', combo_mean);
fprintf('  combined CI95 = %.2f%%\n', combo_CI95_pct);

%% ====================== WRITE CSV =====================================
T_out = table( ...
    {'Digitisation'; 'Tracking'; 'Combined'}, ...
    [A_digit_std; A_track_std; combo_std], ...
    [A_digit_mean; A_track_mean; combo_mean], ...
    [digit_CI95_pct; track_CI95_pct; combo_CI95_pct], ...
    'VariableNames', {'source', 'sigma_mm2', 'mean_A_mm2', 'CI95_pct'});
writetable(T_out, outCsv);
fprintf('\nCSV written: %s\n', outCsv);

%% ====================== BAR CHART ======================================
labels = {'Digitisation', 'Tracking', 'Combined'};
values = [digit_CI95_pct, track_CI95_pct, combo_CI95_pct];
colors = [colDigit; colTracking; colCombined];

fig = figure('Color','w','Position',[60 60 1100 800]);
ax = axes('Parent', fig); hold(ax,'on'); box(ax,'on'); grid(ax,'on');
ax.GridAlpha = 0.25;

% Draw bars one at a time so we can colour them individually
for i = 1:numel(values)
    b = bar(ax, i, values(i), barWidth, 'FaceColor', colors(i,:), ...
        'EdgeColor', 'k', 'LineWidth', barEdgeW);
    % Value label on top of bar
    text(ax, i, values(i) + 0.4, sprintf('\\pm%.1f%%', values(i)), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'FontSize', fontBarVal, 'FontWeight', 'bold');
end

% Acceptance band reference line (Gu & Pandy 2020)
yLineY = acceptanceBandPct;
yline(yLineY, '--', 'LineWidth', 2.5, 'Color', colBand, ...
    'HandleVisibility','off');

% Label the acceptance line (positioned at the right, above the line)
xLim = [0.4, 3.6];
xlim(ax, xLim);
text(ax, xLim(2)-0.05, yLineY + 0.5, ...
    sprintf('Gu & Pandy (2020) \\pm%d%% acceptance band', acceptanceBandPct), ...
    'HorizontalAlignment','right', 'VerticalAlignment','bottom', ...
    'FontSize', fontAccept, 'FontWeight','bold', 'Color', colBand);

% Axes formatting
set(ax, 'XTick', 1:numel(values), 'XTickLabel', labels);
ax.FontSize       = fontTick;
ax.FontWeight     = 'bold';
ax.LineWidth      = 1.5;
ax.TickDir        = 'out';

ylabel(ax, 'Uncertainty on contact area  (\pm95% CI, % of mean)', ...
    'FontSize', fontLabel, 'FontWeight','bold');

yMax = max(max(values), acceptanceBandPct) * 1.25;
ylim(ax, [0, yMax]);

title(ax, 'Error budget   |   contact-area uncertainty', ...
    'FontSize', fontTitle, 'FontWeight','bold');

% Save
exportgraphics(fig, outPng, 'Resolution', 300, 'BackgroundColor', 'white');
fprintf('PNG written: %s\n', outPng);

fprintf('\n========================================================\n');
fprintf(' ERROR BUDGET\n');
fprintf('========================================================\n');
fprintf('  Digitisation:  \xB1%.1f%%   (sigma %.1f mm^2 over mean %.1f mm^2)\n', ...
    digit_CI95_pct, A_digit_std, A_digit_mean);
fprintf('  Tracking:      \xB1%.1f%%   (sigma %.1f mm^2 over mean %.1f mm^2, RMS-pooled)\n', ...
    track_CI95_pct, A_track_std, A_track_mean);
fprintf('  Combined:      \xB1%.1f%%   (quadrature; sigma %.1f mm^2 over mean %.1f mm^2)\n', ...
    combo_CI95_pct, combo_std, combo_mean);
fprintf('  Acceptance band (Gu & Pandy 2020): \xB1%d%%\n', acceptanceBandPct);
fprintf('========================================================\n');