% plot_Tolerance_sweep_tracking_error_for_poster.m
% -------------------------------------------------------------------------
% POSTER version of plot_Tolerance_sweep_tracking_error.m:
%   * Larger fonts on all 4 plots (axes, title, legend, ticks)
%   * Thick lines but SMALL markers
%   * +/-15% band drawn as DOTTED lines (analytical reference stays solid)
%   * Output files suffixed _for_poster
% -------------------------------------------------------------------------

clear; clc; close all;

%% =========================== USER SETTINGS ============================
csvFile           = 'Tolerance_sweep_tracking_error.csv';
projectRoot       = project_root();
analyticalArea_mm2 = 2880;

bandPct       = 15;
bandUpper     = analyticalArea_mm2 * (1 + bandPct/100);
bandLower     = analyticalArea_mm2 * (1 - bandPct/100);

conditions = {'Static', 'forward_backwards', 'side_to_side', 'up_down'};
nCond      = numel(conditions);
condColors = lines(nCond);

% ============ POSTER FONT / LINE SETTINGS ============
posterFont.title    = 34;
posterFont.label    = 32;
posterFont.tick     = 28;
posterFont.legend   = 26;
posterFont.sgtitle  = 38;
posterFont.weight   = 'normal';
posterLine.width    = 3.8;
posterLine.meanWidth= 5.0;
posterLine.marker   = 6;     % small markers
posterLine.refWidth = 2.2;
posterLegendLoc     = 'northeast';
% =====================================================

% Mean line styling
meanLineColor  = [0 0 0];
meanMarker     = 'o';
meanMarkerFace = [0 0 0];

suffix = '_for_poster';

%% =============================== LOAD =================================
csvPath = fullfile(projectRoot, csvFile);
assert(exist(csvPath,'file')==2, 'Cannot find %s', csvPath);
T = readtable(csvPath);

fprintf('Read %s  (%d rows, %d cols)\n', csvPath, height(T), width(T));

%% ============= Pre-aggregate per-tolerance mean across conditions =======
tol_axis = unique(T.tol_mm);
nTol     = numel(tol_axis);

meanA_byCond   = nan(nTol, nCond);
pctDiff_byCond = nan(nTol, nCond);
stdA_byCond    = nan(nTol, nCond);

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
fig1 = figure('Color','w','Position',[60 60 1400 800], 'Visible','off');
hold on; grid on;

for c = 1:nCond
    cond = conditions{c};
    sel  = strcmp(string(T.condition), cond);
    if ~any(sel), continue; end
    Tc = sortrows(T(sel,:), 'tol_mm');
    plot(Tc.tol_mm, Tc.mean_A_mm2, '-o', 'LineWidth', posterLine.width, ...
        'Color', condColors(c,:), 'MarkerFaceColor', condColors(c,:), ...
        'MarkerSize', posterLine.marker, 'DisplayName', cond);
end

% MEAN of conditions
plot(tol_axis, meanA_mean, '-', 'Marker', meanMarker, ...
    'LineWidth', posterLine.meanWidth, ...
    'MarkerSize', posterLine.marker, 'Color', meanLineColor, ...
    'MarkerFaceColor', meanMarkerFace, ...
    'DisplayName', sprintf('MEAN of %d conditions', nCond));

% Reference band: analytical solid, +/-15% dotted
yline(analyticalArea_mm2, 'k-', 'LineWidth', 1.8, ...
    'DisplayName', sprintf('analytical = %.0f mm^2', analyticalArea_mm2));
yline(bandUpper, 'k:', 'LineWidth', posterLine.refWidth, 'HandleVisibility','off');
yline(bandLower, 'k:', 'LineWidth', posterLine.refWidth, 'HandleVisibility','off');

set(gca, 'FontSize', posterFont.tick, 'LineWidth', 1.4);
xlabel('Contact tolerance (mm)', ...
    'FontSize', posterFont.label, 'FontWeight', posterFont.weight);
ylabel('Mean contact (mm^2)', ...
    'FontSize', posterFont.label, 'FontWeight', posterFont.weight);
legend('Location', 'southeast', 'Interpreter', 'none', ...
    'FontSize', posterFont.legend);

outFile1 = fullfile(projectRoot, ['tracking_sweep_meanArea_vs_tol' suffix '.png']);
exportgraphics(fig1, outFile1, 'Resolution', 200);
close(fig1);
fprintf('Wrote: %s\n', outFile1);

%% =================== 2. PER-REP AREAS (2x2 GRID) ======================
fig2 = figure('Color','w','Position',[60 60 1600 1100], 'Visible','off');
sgtitle('Per-rep contact area vs tolerance', ...
    'FontSize', posterFont.sgtitle, 'FontWeight', posterFont.weight);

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
        plot(ax, Tc.tol_mm, Tc.(col), '-o', 'LineWidth', posterLine.width-1, ...
            'Color', [repColors_local(r,:) 0.7], ...
            'MarkerFaceColor', repColors_local(r,:), ...
            'MarkerSize', posterLine.marker, ...
            'DisplayName', sprintf('rep %d', r));
    end

    plot(ax, Tc.tol_mm, Tc.mean_A_mm2, 'k-o', ...
        'LineWidth', posterLine.meanWidth, ...
        'MarkerFaceColor', 'k', 'MarkerSize', posterLine.marker, ...
        'DisplayName', 'mean of 5 reps');

    yline(ax, analyticalArea_mm2, 'r-', 'LineWidth', 1.6, ...
        'DisplayName', sprintf('analytical = %.0f', analyticalArea_mm2));
    yline(ax, bandUpper, 'r:', 'LineWidth', posterLine.refWidth, 'HandleVisibility','off');
    yline(ax, bandLower, 'r:', 'LineWidth', posterLine.refWidth, 'HandleVisibility','off');

    set(ax, 'FontSize', posterFont.tick-2, 'LineWidth', 1.4);
    xlabel(ax, 'Contact tolerance (mm)', ...
        'FontSize', posterFont.label-2, 'FontWeight', posterFont.weight);
    ylabel(ax, 'Contact area (mm^2)', ...
        'FontSize', posterFont.label-2, 'FontWeight', posterFont.weight);
    title(ax, cond, 'Interpreter','none', ...
        'FontSize', posterFont.title-2, 'FontWeight', posterFont.weight);
    if c == 1
        legend(ax, 'Location', posterLegendLoc, ...
            'FontSize', posterFont.legend-2);
    end
end

outFile2 = fullfile(projectRoot, ['tracking_sweep_perRep_vs_tol' suffix '.png']);
exportgraphics(fig2, outFile2, 'Resolution', 200);
close(fig2);
fprintf('Wrote: %s\n', outFile2);

%% =================== 3. PERCENT DIFFERENCE ============================
fig3 = figure('Color','w','Position',[60 60 1400 800], 'Visible','off');
hold on; grid on;

for c = 1:nCond
    cond = conditions{c};
    sel  = strcmp(string(T.condition), cond);
    if ~any(sel), continue; end
    Tc = sortrows(T(sel,:), 'tol_mm');
    plot(Tc.tol_mm, Tc.pct_diff_from_analytical, '-o', ...
        'LineWidth', posterLine.width, 'Color', condColors(c,:), ...
        'MarkerFaceColor', condColors(c,:), ...
        'MarkerSize', posterLine.marker, 'DisplayName', cond);
end

plot(tol_axis, pctDiff_mean, '-', 'Marker', meanMarker, ...
    'LineWidth', posterLine.meanWidth, ...
    'MarkerSize', posterLine.marker, 'Color', meanLineColor, ...
    'MarkerFaceColor', meanMarkerFace, ...
    'DisplayName', sprintf('MEAN of %d conditions', nCond));

yline(0,        'k-', 'LineWidth', 1.8, 'DisplayName', 'analytical (0%)');
yline( bandPct, 'k:', 'LineWidth', posterLine.refWidth, 'HandleVisibility','off');
yline(-bandPct, 'k:', 'LineWidth', posterLine.refWidth, 'HandleVisibility','off');

set(gca, 'FontSize', posterFont.tick, 'LineWidth', 1.4);
xlabel('Contact tolerance (mm)', ...
    'FontSize', posterFont.label, 'FontWeight', posterFont.weight);
ylabel('% difference from analytical', ...
    'FontSize', posterFont.label, 'FontWeight', posterFont.weight);
title('% difference from analytical contact area vs tolerance', ...
    'FontSize', posterFont.title, 'FontWeight', posterFont.weight);
legend('Location', 'southeast', 'Interpreter', 'none', ...
    'FontSize', posterFont.legend);

outFile3 = fullfile(projectRoot, ['tracking_sweep_pctDiff_vs_tol' suffix '.png']);
exportgraphics(fig3, outFile3, 'Resolution', 200);
close(fig3);
fprintf('Wrote: %s\n', outFile3);

%% =================== 4. STD ACROSS REPS ===============================
fig4 = figure('Color','w','Position',[60 60 1400 800], 'Visible','off');
hold on; grid on;

for c = 1:nCond
    cond = conditions{c};
    sel  = strcmp(string(T.condition), cond);
    if ~any(sel), continue; end
    Tc = sortrows(T(sel,:), 'tol_mm');
    plot(Tc.tol_mm, Tc.std_A_mm2, '-o', ...
        'LineWidth', posterLine.width, 'Color', condColors(c,:), ...
        'MarkerFaceColor', condColors(c,:), ...
        'MarkerSize', posterLine.marker, 'DisplayName', cond);
end

plot(tol_axis, stdA_mean, '-', 'Marker', meanMarker, ...
    'LineWidth', posterLine.meanWidth, ...
    'MarkerSize', posterLine.marker, 'Color', meanLineColor, ...
    'MarkerFaceColor', meanMarkerFace, ...
    'DisplayName', sprintf('MEAN of %d conditions', nCond));

set(gca, 'FontSize', posterFont.tick, 'LineWidth', 1.4);
xlabel('Contact tolerance (mm)', ...
    'FontSize', posterFont.label, 'FontWeight', posterFont.weight);
ylabel('Std of mean contact area across 5 reps (mm^2)', ...
    'FontSize', posterFont.label, 'FontWeight', posterFont.weight);
title('Rep-to-rep spread vs tolerance', ...
    'FontSize', posterFont.title, 'FontWeight', posterFont.weight);
legend('Location', posterLegendLoc, 'Interpreter', 'none', ...
    'FontSize', posterFont.legend);

outFile4 = fullfile(projectRoot, ['tracking_sweep_stdAcrossReps_vs_tol' suffix '.png']);
exportgraphics(fig4, outFile4, 'Resolution', 200);
close(fig4);
fprintf('Wrote: %s\n', outFile4);

fprintf('\nDone. Poster-sized figures saved with suffix "%s".\n', suffix);