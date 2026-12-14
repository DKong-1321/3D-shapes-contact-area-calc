% make_mc_poster_figure.m
% Monte Carlo contact-area uncertainty figure for MMO-10 (poster Figure 5).

clear; clc;

%% --- settings ---
matFile      = 'mc_results_20260528_234134.mat';   % your results file
specimenName = 'MMO-10';                            % which specimen to plot
outPng       = 'poster_fig5_MMO-10.png';

%% --- load + select specimen ---
S = load(matFile);                 % gives allResults
names = arrayfun(@(x) string(x.name), S.allResults);
idx   = find(names == specimenName, 1);
assert(~isempty(idx), 'Specimen %s not found in %s', specimenName, matFile);
r = S.allResults(idx);

At   = r.A_trials;                 % frames x trials
flex = r.flex_deg(:);

% safety: ensure orientation is frames x trials
if size(At,1) ~= numel(flex) && size(At,2) == numel(flex)
    At = At.';
end

%% --- stats (percentiles respect the >=0 bound; mean+/-SD would go negative) ---
mu  = mean(At, 2, 'omitnan');
p05 = prctile(At,  5, 2);   p95 = prctile(At, 95, 2);
p25 = prctile(At, 25, 2);   p75 = prctile(At, 75, 2);

%% --- colours ---
cBandOuter = [0.62 0.79 0.88];     % 5-95th
cBandInner = [0.26 0.57 0.78];     % IQR
cMean      = [0 0 0];

%% --- plot ---
fig = figure('Color','w','Position',[100 100 1400 950]); hold on; box off;

% faint spaghetti (one line per trial)
hs = plot(flex, At, 'Color', [0.35 0.35 0.35], 'LineWidth', 0.6);
for k = 1:numel(hs), hs(k).Color(4) = 0.35; end          % alpha
set(hs(2:end), 'HandleVisibility','off');                % only one legend entry
hs(1).DisplayName = sprintf('%d MC trials', size(At,2));

% bands
fill([flex; flipud(flex)], [p05; flipud(p95)], cBandOuter, ...
     'EdgeColor','none', 'FaceAlpha',0.55, 'DisplayName','5–95th percentile');
fill([flex; flipud(flex)], [p25; flipud(p75)], cBandInner, ...
     'EdgeColor','none', 'FaceAlpha',0.45, 'DisplayName','IQR (25–75th)');

% mean
plot(flex, mu, '-o', 'Color',cMean, 'LineWidth',3, ...
     'MarkerFaceColor',cMean, 'MarkerSize',6, 'DisplayName','Monte Carlo mean');

%% --- cosmetics ---
xlim([0 120]); ylim([0 inf]);
xlabel('Knee flexion (deg)', 'FontWeight','bold');
ylabel('PF contact area (mm^2)', 'FontWeight','bold');
legend('Location','northeast'); legend boxon;
set(gca,'FontSize',32,'LineWidth',1,'TickDir','out');
grid on; ax = gca; ax.GridAlpha = 0.12;

%% --- export ---
exportgraphics(fig, outPng, 'Resolution', 300);
fprintf('Saved %s  (peak mean %.0f mm^2)\n', outPng, max(mu));