% plot_Tolerance_sweep_tracking_error.m
% -------------------------------------------------------------------------
% Read Tolerance_sweep_tracking_error.csv and produce 4 plots.
% Each plot shows the per-condition lines plus a MEAN-OF-CONDITIONS line.
% The +/-15% band lines are drawn but kept out of the legend.
% -------------------------------------------------------------------------

clear; clc; close all;

%% =========================== USER SETTINGS ============================
csvFile           = 'Tolerance_sweep_tracking_error.csv';
projectRoot       = project_root();
analyticalArea_mm2 = 2880;

% Band bounds (currently +/-15%)
bandPct       = 15;
bandUpper     = analyticalArea_mm2 * (1 + bandPct/100);
bandLower     = analyticalArea_mm2 * (1 - bandPct/100);

% Condition order/colour for plotting
conditions = {'Static', 'forward_backwards', 'side_to_side', 'up_down'};
nCond      = numel(conditions);
condColors = lines(nCond);

% Mean line styling
meanLineColor = [0 0 0];
meanLineWidth = 3.0;
meanMarker    = 'o';

%% =============================== LOAD =================================
csvPath = fullfile(projectRoot, csvFile);
assert(exist(csvPath,'file')==2, 'Cannot find %s', csvPath);
T = readtable(csvPath);

fprintf('Read %s  (%d rows, %d cols)\n', csvPath, height(T), width(T));
fprintf('Columns: %s\n', strjoin(T.Properties.VariableNames, ', '));

%% ============= Pre-aggregate per-tolerance mean across conditions =======
tol_axis = unique(T.tol_mm);
nTol     = numel(tol_axis);

meanA_byCond     = nan(nTol, nCond);
pctDiff_byCond   = nan(nTol, nCond);
stdA_byCond      = nan(nTol, nCond);

for c = 1:nCond
    cond = conditions{c};
    sel  = strcmp(string(T.condition), cond);
    if ~any(sel), continue; end
    Tc = sortrows(T(sel,:), 'tol_mm');
    [~, ia, ib] = intersect(tol_axis, Tc.tol_mm);
    meanA_byCond(ia, c)   = Tc.mean_A_mm2(ib);
    pctDiff_byCond(ia, c) = Tc.pct_diff_from_analytical(ib);
    stdA_byCond(ia, c)    = Tc.std_A_mm2(ib);
end

meanA_mean   = mean(meanA_byCond,   2, 'omitnan');
pctDiff_mean = mean(pctDiff_byCond, 2, 'omitnan');
stdA_mean    = mean(stdA_byCond,    2, 'omitnan');

%% =================== 1. MEAN AREA vs TOL ==============================
fig1 = figure('Color','w','Position',[60 60 1100 650], 'Visible','off');
hold on; grid on;

for c = 1:nCond
    cond = conditions{c};
    sel  = strcmp(string(T.condition), cond);
    if ~any(sel), continue; end
    Tc = sortrows(T(sel,:), 'tol_mm');
    plot(Tc.tol_mm, Tc.mean_A_mm2, '-o', 'LineWidth', 2, ...
        'Color', condColors(c,:), 'MarkerFaceColor', condColors(c,:), ...
        'MarkerSize', 5, 'DisplayName', cond);
end

% MEAN of conditions
plot(tol_axis, meanA_mean, '-', 'Marker', meanMarker, 'LineWidth', meanLineWidth, ...
    'MarkerSize', 5, 'Color', meanLineColor, 'MarkerFaceColor', [0.3 0.3 0.3], ...
    'DisplayName', sprintf('MEAN of %d conditions', nCond));

% Reference band
yline(analyticalArea_mm2, 'k-', 'LineWidth', 1.5, ...
    'DisplayName', sprintf('analytical = %.0f mm^2', analyticalArea_mm2));
yline(bandUpper, 'k-', 'LineWidth', 1.0, 'HandleVisibility','off');
yline(bandLower, 'k-', 'LineWidth', 1.0, 'HandleVisibility','off');

xlabel('Contact tolerance (mm)');
ylabel('Mean contact area across 5 reps (mm^2)');
title('Tracking error: mean contact area vs tolerance');
legend('Location','best','Interpreter','none');

outFile1 = fullfile(projectRoot, 'tracking_sweep_meanArea_vs_tol.png');
exportgraphics(fig1, outFile1, 'Resolution', 200);
close(fig1);
fprintf('Wrote: %s\n', outFile1);

%% =================== 2. PER-REP AREAS (2x2 GRID) ======================
fig2 = figure('Color','w','Position',[60 60 1300 900], 'Visible','off');
sgtitle('Per-rep contact area vs tolerance');

for c = 1:nCond
    cond = conditions{c};
    sel  = strcmp(string(T.condition), cond);
    if ~any(sel), continue; end
    Tc = sortrows(T(sel,:), 'tol_mm');

    ax = subplot(2, 2, c);
    hold(ax,'on'); grid(ax,'on');

    repCols = {'A_rep1_mm2','A_rep2_mm2','A_rep3_mm2','A_rep4_mm2','A_rep5_mm2'};
    repColors_local = lines(5);
    for r = 1:5
        col = repCols{r};
        if ~ismember(col, Tc.Properties.VariableNames), continue; end
        plot(ax, Tc.tol_mm, Tc.(col), '-o', 'LineWidth', 0.8, ...
            'Color', [repColors_local(r,:) 0.6], ...
            'MarkerFaceColor', repColors_local(r,:), ...
            'MarkerSize', 5, ...
            'DisplayName', sprintf('rep %d', r));
    end

    plot(ax, Tc.tol_mm, Tc.mean_A_mm2, 'k-o', 'LineWidth', 2.0, ...
        'MarkerFaceColor', 'k', 'MarkerSize', 5, ...
        'DisplayName', 'mean of 5 reps');

    yline(ax, analyticalArea_mm2, 'r-', 'LineWidth', 1.2, ...
        'DisplayName', sprintf('analytical = %.0f', analyticalArea_mm2));
    yline(ax, bandUpper, 'r-', 'LineWidth', 0.8, 'HandleVisibility','off');
    yline(ax, bandLower, 'r-', 'LineWidth', 0.8, 'HandleVisibility','off');

    xlabel(ax, 'Contact tolerance (mm)');
    ylabel(ax, 'Contact area (mm^2)');
    title(ax, cond, 'Interpreter','none');
    if c == 1
        legend(ax, 'Location','best');
    end
end

outFile2 = fullfile(projectRoot, 'tracking_sweep_perRep_vs_tol.png');
exportgraphics(fig2, outFile2, 'Resolution', 200);
close(fig2);
fprintf('Wrote: %s\n', outFile2);

%% =================== 3. PERCENT DIFFERENCE ============================
fig3 = figure('Color','w','Position',[60 60 1100 650], 'Visible','off');
hold on; grid on;

for c = 1:nCond
    cond = conditions{c};
    sel  = strcmp(string(T.condition), cond);
    if ~any(sel), continue; end
    Tc = sortrows(T(sel,:), 'tol_mm');
    plot(Tc.tol_mm, Tc.pct_diff_from_analytical, '-o', 'LineWidth', 2, ...
        'Color', condColors(c,:), 'MarkerFaceColor', condColors(c,:), ...
        'MarkerSize', 5, 'DisplayName', cond);
end

% MEAN of conditions
plot(tol_axis, pctDiff_mean, '-', 'Marker', meanMarker, 'LineWidth', meanLineWidth, ...
    'MarkerSize', 5, 'Color', meanLineColor, 'MarkerFaceColor', [0.3 0.3 0.3], ...
    'DisplayName', sprintf('MEAN of %d conditions', nCond));

yline(0,        'k-', 'LineWidth', 1.2, 'DisplayName', 'analytical (0%)');
yline( bandPct, 'k-', 'LineWidth', 1.0, 'HandleVisibility','off');
yline(-bandPct, 'k-', 'LineWidth', 1.0, 'HandleVisibility','off');

xlabel('Contact tolerance (mm)');
ylabel('% difference from analytical');
title('Tracking error: % difference from analytical contact area vs tolerance');
legend('Location','best','Interpreter','none');

outFile3 = fullfile(projectRoot, 'tracking_sweep_pctDiff_vs_tol.png');
exportgraphics(fig3, outFile3, 'Resolution', 200);
close(fig3);
fprintf('Wrote: %s\n', outFile3);

%% =================== 4. STD ACROSS REPS ===============================
fig4 = figure('Color','w','Position',[60 60 1100 650], 'Visible','off');
hold on; grid on;

for c = 1:nCond
    cond = conditions{c};
    sel  = strcmp(string(T.condition), cond);
    if ~any(sel), continue; end
    Tc = sortrows(T(sel,:), 'tol_mm');
    plot(Tc.tol_mm, Tc.std_A_mm2, '-o', 'LineWidth', 2, ...
        'Color', condColors(c,:), 'MarkerFaceColor', condColors(c,:), ...
        'MarkerSize', 5, 'DisplayName', cond);
end

% MEAN of conditions
plot(tol_axis, stdA_mean, '-', 'Marker', meanMarker, 'LineWidth', meanLineWidth, ...
    'MarkerSize', 5, 'Color', meanLineColor, 'MarkerFaceColor', [0.3 0.3 0.3], ...
    'DisplayName', sprintf('MEAN of %d conditions', nCond));

xlabel('Contact tolerance (mm)');
ylabel('Std of mean contact area across 5 reps (mm^2)');
title('Tracking error: rep-to-rep spread vs tolerance');
legend('Location','best','Interpreter','none');

outFile4 = fullfile(projectRoot, 'tracking_sweep_stdAcrossReps_vs_tol.png');
exportgraphics(fig4, outFile4, 'Resolution', 200);
close(fig4);
fprintf('Wrote: %s\n', outFile4);

fprintf('\nDone.\n');