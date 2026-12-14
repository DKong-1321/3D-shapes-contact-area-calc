% plot_mc_spaghetti.m
% -------------------------------------------------------------------------
% Loads mc_results.mat and produces poster figures with three layers:
%   1. Thin grey traces for every Monte Carlo trial (the spaghetti)
%   2. Shaded band showing mean +/- 1.96 SD  (the 95% CI)
%   3. Bold mean line on top
%
% Outputs:
%   - mc_spaghetti_<specimen>.png   (one per specimen)
%   - mc_spaghetti_all.png          (all specimens, mean+band only, no spaghetti)
% -------------------------------------------------------------------------

clear; clc; close all;

%% =========================== USER SETTINGS ============================
projectRoot = project_root();
if isempty(projectRoot), projectRoot = pwd; end

matFile = fullfile(projectRoot, 'mc_out', 'mc_results_20260528_234134.mat');
outDir  = fullfile(projectRoot, 'mc_out');
if ~exist(outDir,'dir'), mkdir(outDir); end

% Style
markerSize     = 5;
meanLineWidth  = 2.2;
trialLineWidth = 0.5;
trialAlpha     = 0.15;    % transparency of individual trial lines
bandAlpha      = 0.25;    % transparency of 95% CI band
ciFactor       = 1.96;    % 95% CI multiplier

%% =============================== LOAD =================================
assert(exist(matFile,'file')==2, 'Cannot find %s', matFile);
S = load(matFile);
allResults = S.allResults;
nTrials    = S.nTrials;
tol_mm     = S.tol;

fprintf('Loaded %d specimens, %d trials each, tol = %.2f mm\n', ...
    numel(allResults), nTrials, tol_mm);

%% =================== PER-SPECIMEN SPAGHETTI FIGURES ===================
for s = 1:numel(allResults)
    r = allResults(s);

    fig = figure('Color','w','Position',[60 60 950 600], 'Visible','off');
    hold on; grid on; box on;

    % --- Layer 1: spaghetti lines (every individual trial) ---
    %     We use a single 'plot' call with NaN-separated columns for speed,
    %     and set the colour with alpha for the see-through effect.
    flexCol = r.flex_deg(:);
    nFrames = numel(flexCol);
    % Plot all trials as a single graphics object using transparent grey
    hSpag = plot(flexCol, r.A_trials, '-', 'LineWidth', trialLineWidth, ...
        'Color', [0.4 0.4 0.4 trialAlpha], 'HandleVisibility', 'off');
    % Tag one of them for the legend
    if ~isempty(hSpag)
        set(hSpag(1), 'DisplayName', sprintf('%d MC trials', nTrials), ...
            'HandleVisibility', 'on');
    end

    % --- Layer 2: 95% CI shaded band ---
    upperCI = r.A_mean + ciFactor * r.A_std;
    lowerCI = r.A_mean - ciFactor * r.A_std;
    fill([flexCol; flipud(flexCol)], ...
         [lowerCI; flipud(upperCI)], ...
         [0.20 0.50 0.85], 'EdgeColor', 'none', ...
         'FaceAlpha', bandAlpha, ...
         'DisplayName', sprintf('mean \\pm %.2f SD (95%% CI)', ciFactor));

    % --- Layer 3: bold mean line on top ---
    plot(flexCol, r.A_mean, 'k-o', ...
        'LineWidth', meanLineWidth, ...
        'MarkerFaceColor', 'k', ...
        'MarkerSize', markerSize, ...
        'DisplayName', 'MC mean');

    xlabel('Knee flexion (deg)');
    ylabel('Contact area (mm^2)');
    title(sprintf('%s: contact area with propagated tracking uncertainty (N=%d)', ...
        r.name, nTrials));
    legend('Location','best');

    % Clamp lower y to 0 since contact area can't be negative
    yl = ylim; ylim([0, yl(2)]);

    outPng = fullfile(outDir, sprintf('mc_spaghetti_%s.png', r.name));
    exportgraphics(fig, outPng, 'Resolution', 200);
    close(fig);
    fprintf('Wrote: %s\n', outPng);
end

%% =================== COMBINED (mean + 95% CI, no spaghetti) ===========
% Spaghetti from all 3 specimens stacked would be unreadable, so this
% version shows just the mean and 95% CI band per specimen.

fig = figure('Color','w','Position',[60 60 950 600], 'Visible','off');
hold on; grid on; box on;

cmap = lines(numel(allResults));

for s = 1:numel(allResults)
    r = allResults(s);

    upperCI = r.A_mean + ciFactor * r.A_std;
    lowerCI = r.A_mean - ciFactor * r.A_std;

    % Band
    fill([r.flex_deg; flipud(r.flex_deg)], ...
         [lowerCI; flipud(upperCI)], ...
         cmap(s,:), 'EdgeColor','none', 'FaceAlpha', 0.18, ...
         'HandleVisibility','off');

    % Mean
    plot(r.flex_deg, r.A_mean, '-o', 'Color', cmap(s,:), ...
        'LineWidth', meanLineWidth, ...
        'MarkerFaceColor', cmap(s,:), ...
        'MarkerSize', markerSize, ...
        'DisplayName', r.name);
end

xlabel('Knee flexion (deg)');
ylabel('Contact area (mm^2)');
title(sprintf('All specimens: contact area \\pm 95%% CI (N=%d trials each)', nTrials));
legend('Location','best');
yl = ylim; ylim([0, yl(2)]);

outPng = fullfile(outDir, 'mc_spaghetti_all.png');
exportgraphics(fig, outPng, 'Resolution', 200);
close(fig);
fprintf('Wrote: %s\n', outPng);

fprintf('\nDone.\n');