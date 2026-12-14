% compute_finalTrackingError.m
% -------------------------------------------------------------------------
% Read Tolerance_sweep_tracking_error.csv and report the final tracking
% error at tol = 1.5 mm.
%
% Per-condition value:
%   error_% = 1.96 * sigma_i / mean_A_i * 100
%
% Combined value (RMS pooling of the per-condition sigmas):
%   sigma_total = sqrt(mean(sigma_i^2))   over the 4 motion conditions
%   mean_A_avg  = mean(mean_A_i)
%   error_%     = 1.96 * sigma_total / mean_A_avg * 100
%
% Outputs:
%   - Console table
%   - finalTrackingError_tol1.40mm.csv  (4 condition rows + 1 COMBINED row)
%   - finalTrackingError_tol1.40mm.png  (bar chart with the COMBINED bar)
% -------------------------------------------------------------------------

clear; clc; close all;

%% =========================== USER SETTINGS ============================
projectRoot = project_root();
if isempty(projectRoot), projectRoot = pwd; end

csvFile     = fullfile(projectRoot, 'Tolerance_sweep_tracking_error.csv');
targetTol   = 1.5;          % mm
ciFactor    = 1.96;         % 95% CI multiplier
conditions  = {'Static', 'forward_backwards', 'side_to_side', 'up_down'};

outCsv = fullfile(projectRoot, sprintf('finalTrackingError_tol%.2fmm.csv', targetTol));
outPng = fullfile(projectRoot, sprintf('finalTrackingError_tol%.2fmm.png', targetTol));

%% =============================== LOAD =================================
assert(exist(csvFile,'file')==2, 'Cannot find %s', csvFile);
T = readtable(csvFile);
fprintf('Read %s  (%d rows)\n', csvFile, height(T));
fprintf('Target tolerance: %.2f mm\n\n', targetTol);

%% =================== EXTRACT PER-CONDITION VALUES =====================
nCond           = numel(conditions);
mean_A_arr      = nan(nCond, 1);
sigma_A_arr     = nan(nCond, 1);
ci_abs_arr      = nan(nCond, 1);
ci_pct_arr      = nan(nCond, 1);
tol_found_arr   = nan(nCond, 1);
rep_vals_cell   = cell(nCond, 1);

for c = 1:nCond
    cond = conditions{c};
    sel  = strcmp(string(T.condition), cond);
    if ~any(sel)
        warning('Condition "%s" not found in CSV.', cond);
        continue;
    end
    Tc = T(sel, :);

    [dTol, idx] = min(abs(Tc.tol_mm - targetTol));
    if dTol > 0.05
        warning('Closest tol for %s is %.3f mm (off by %.3f)', cond, Tc.tol_mm(idx), dTol);
    end
    row = Tc(idx, :);

    tol_found_arr(c) = row.tol_mm;
    mean_A_arr(c)    = row.mean_A_mm2;
    sigma_A_arr(c)   = row.std_A_mm2;
    ci_abs_arr(c)    = ciFactor * row.std_A_mm2;
    ci_pct_arr(c)    = 100 * ci_abs_arr(c) / row.mean_A_mm2;

    repCols = {'A_rep1_mm2','A_rep2_mm2','A_rep3_mm2','A_rep4_mm2','A_rep5_mm2'};
    reps = nan(1, numel(repCols));
    for r = 1:numel(repCols)
        if ismember(repCols{r}, Tc.Properties.VariableNames)
            reps(r) = row.(repCols{r});
        end
    end
    rep_vals_cell{c} = reps;
end

%% =================== COMBINED (RMS-POOLED) ============================
% RMS-pool the per-condition sigmas, then divide by average mean_A.
% Skip any NaN entries (e.g. if a condition was missing).
valid = ~isnan(sigma_A_arr) & ~isnan(mean_A_arr);
nValid = sum(valid);
if nValid == 0
    error('No valid conditions found.');
end

sigma_total = sqrt(mean(sigma_A_arr(valid).^2));
mean_A_avg  = mean(mean_A_arr(valid));
ci_abs_tot  = ciFactor * sigma_total;
ci_pct_tot  = 100 * ci_abs_tot / mean_A_avg;

%% =================== CONSOLE REPORT ===================================
fprintf('Final tracking error at tol = %.2f mm  (95%% CI = +/- %.2f * sigma)\n', ...
    targetTol, ciFactor);
fprintf('-----------------------------------------------------------------\n');
fprintf('%-20s  %10s  %10s  %12s  %10s\n', ...
    'condition', 'mean_A', 'sigma', '+/- CI mm^2', '+/- CI %');
fprintf('-----------------------------------------------------------------\n');
for c = 1:nCond
    fprintf('%-20s  %10.2f  %10.2f  %12.2f  %9.2f%%\n', ...
        conditions{c}, mean_A_arr(c), sigma_A_arr(c), ci_abs_arr(c), ci_pct_arr(c));
end
fprintf('-----------------------------------------------------------------\n');
fprintf('%-20s  %10.2f  %10.2f  %12.2f  %9.2f%%   <- RMS-pooled over %d conditions\n', ...
    'COMBINED', mean_A_avg, sigma_total, ci_abs_tot, ci_pct_tot, nValid);
fprintf('-----------------------------------------------------------------\n');
fprintf('\nFINAL ANSWER: contact area at tol=%.2f mm is %.1f mm^2 +/- %.2f%% (95%% CI)\n', ...
    targetTol, mean_A_avg, ci_pct_tot);

%% =================== WRITE CSV ========================================
outTbl = table( ...
    string([conditions(:); {'COMBINED'}]), ...
    [tol_found_arr; targetTol], ...
    [mean_A_arr; mean_A_avg], ...
    [sigma_A_arr; sigma_total], ...
    [ci_abs_arr; ci_abs_tot], ...
    [ci_pct_arr; ci_pct_tot], ...
    'VariableNames', {'condition','tol_mm','mean_A_mm2','sigma_mm2', ...
                      'CI95_abs_mm2','CI95_pct'});

% Per-rep raw values (only meaningful per-condition; COMBINED row = NaN)
repMatrix = nan(nCond, 5);
for c = 1:nCond
    if ~isempty(rep_vals_cell{c})
        repMatrix(c, 1:numel(rep_vals_cell{c})) = rep_vals_cell{c};
    end
end
repMatrix = [repMatrix; nan(1, 5)];
outTbl.A_rep1_mm2 = repMatrix(:,1);
outTbl.A_rep2_mm2 = repMatrix(:,2);
outTbl.A_rep3_mm2 = repMatrix(:,3);
outTbl.A_rep4_mm2 = repMatrix(:,4);
outTbl.A_rep5_mm2 = repMatrix(:,5);

writetable(outTbl, outCsv);
fprintf('\nWrote: %s\n', outCsv);

%% =================== BAR CHART ========================================
fig = figure('Color','w','Position',[100 100 1100 600], 'Visible','off');
hold on; grid on; box on;

allLabels = [conditions, {'COMBINED'}];
allMeans  = [mean_A_arr; mean_A_avg];
allCIs    = [ci_abs_arr; ci_abs_tot];
allPcts   = [ci_pct_arr; ci_pct_tot];

condCat = categorical(allLabels, allLabels);
colors  = lines(nCond);
combinedColor = [0.3 0.3 0.3];

b = bar(condCat, allMeans, 'FaceColor', 'flat', 'EdgeColor','k');
for c = 1:nCond
    b.CData(c,:) = colors(c,:);
end
b.CData(nCond+1, :) = combinedColor;

errorbar(condCat, allMeans, allCIs, 'k', 'LineStyle','none', ...
    'LineWidth', 1.6, 'CapSize', 14);

yMax = max(allMeans + allCIs);
for c = 1:numel(allLabels)
    yTop = allMeans(c) + allCIs(c);
    text(c, yTop + 0.03 * yMax, ...
        sprintf('\\pm%.2f%%', allPcts(c)), ...
        'HorizontalAlignment','center', 'FontSize', 11, 'FontWeight','bold');
end

ylabel('Contact area (mm^2)');
title(sprintf(['Final tracking error at tol = %.2f mm  (error bars = 95%% CI = \\pm%.2f\\sigma)' ...
    '   COMBINED = RMS-pooled over conditions'], targetTol, ciFactor));
ylim([0, 1.18 * yMax]);

exportgraphics(fig, outPng, 'Resolution', 200);
close(fig);
fprintf('Wrote: %s\n', outPng);

fprintf('\nDone.\n');