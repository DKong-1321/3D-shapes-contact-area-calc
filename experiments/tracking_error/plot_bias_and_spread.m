% plot_bias_and_spread.m
% -------------------------------------------------------------------------
% Bias-and-spread plot for the contact-area error analysis.
%
% Reads the per-condition statistics straight from the "Summary" sheet of
% optical_tracking_error_excludeRun1.xlsx (so nothing is hardcoded) and
% draws, for each camera condition:
%   - a marker at the mean computed contact area      -> BIAS  (distance
%     from the analytical 2880 mm^2 line)
%   - an error bar of +/- sigma_between               -> SPREAD (run-to-run
%     repeatability)
%   - a faint +/- sigma_total bar behind it           -> pooled spread
% with the analytical truth and a +/-15% band drawn for reference.
% -------------------------------------------------------------------------

clear; clc; close all;

%% ===== SETTINGS =====
xlsxFile  = 'optical_tracking_error_excludeRun1.xlsx';   % <-- same folder
sheetName = 'Summary';
analytical = 2880;          % mm^2
bandPct    = 15;            % +/- band to draw (Gu et al. agreement level)
spreadVar  = 'sigma_between_mm2';   % error bar = run-to-run repeatability
outPng     = 'contactArea_bias_and_spread.png';

% Pretty labels (edit order/spelling to taste)
prettyName = containers.Map( ...
    {'Static','forward_backwards','side_to_side','up_down'}, ...
    {'Static','Forward--backward','Side--side','Up--down'});

%% ===== LOAD =====
assert(exist(xlsxFile,'file')==2, 'Cannot find %s', xlsxFile);
T = readtable(xlsxFile, 'Sheet', sheetName, 'VariableNamingRule','preserve');

% readtable can rename columns; normalise access by trimming/matching
vn = string(T.Properties.VariableNames);
getcol = @(name) T{:, find(strcmpi(vn, name), 1)};

cond      = string(getcol('condition'));
meanA     = getcol('mean_A_mm2');
sigBetween= getcol('sigma_between_mm2');
sigTotal  = getcol('sigma_total_mm2');

% spread used for the main error bar
switch lower(spreadVar)
    case 'sigma_between_mm2', spread = sigBetween;  spreadLbl = '\sigma_{between}';
    case 'sigma_total_mm2',   spread = sigTotal;    spreadLbl = '\sigma_{total}';
    otherwise, error('Unknown spreadVar');
end

n = numel(cond);
x = 1:n;

% nice display labels
labels = cell(n,1);
for i = 1:n
    if isKey(prettyName, char(cond(i)))
        labels{i} = prettyName(char(cond(i)));
    else
        labels{i} = char(cond(i));
    end
end

%% ===== PLOT =====
fig = figure('Color','w','Position',[80 80 760 460]);
hold on; grid on; box on;

% +/- band and analytical line (drawn first, behind everything)
xb = [0.4, n+0.6];
yLo = analytical*(1 - bandPct/100);
yHi = analytical*(1 + bandPct/100);
patch([xb fliplr(xb)], [yLo yLo yHi yHi], [0.85 0.90 0.97], ...
    'EdgeColor','none', 'FaceAlpha',0.6, 'HandleVisibility','off');
yline(analytical, 'k-', 'LineWidth',1.3, ...
    'DisplayName', sprintf('Analytical = %d mm^2', analytical));
yline(yLo, 'k--', 'LineWidth',0.8, 'HandleVisibility','off');
yline(yHi, 'k--', 'LineWidth',0.8, ...
    'DisplayName', sprintf('\\pm%d%% band', bandPct));

% faint pooled-spread bar behind the main one
errorbar(x, meanA, sigTotal, 'LineStyle','none', 'Color',[0.7 0.7 0.7], ...
    'LineWidth',6, 'CapSize',0, 'DisplayName','\pm\sigma_{total}');

% main markers: bias (height vs line) + spread (error bar = sigma_between)
errorbar(x, meanA, spread, 'o', 'LineStyle','none', ...
    'MarkerSize',8, 'MarkerFaceColor',[0.20 0.40 0.70], ...
    'MarkerEdgeColor','k', 'Color',[0.20 0.40 0.70], ...
    'LineWidth',1.6, 'CapSize',12, ...
    'DisplayName', sprintf('Mean \\pm %s', spreadLbl));

% annotate each point with its bias in %
for i = 1:n
    biasPct = 100*(meanA(i)-analytical)/analytical;
    text(x(i)+0.12, meanA(i), sprintf('%+.1f%%', biasPct), ...
        'FontSize',9, 'VerticalAlignment','middle');
end

set(gca, 'XTick', x, 'XTickLabel', labels, 'TickLabelInterpreter','tex');
xlim([0.4, n+0.6]);
ylabel('Computed contact area (mm^2)');
xlabel('Camera condition');
title('Contact-area error: bias (vs analytical) and spread (repeatability)');
legend('Location','southoutside','Orientation','horizontal','Box','off');

exportgraphics(fig, outPng, 'Resolution', 200);
fprintf('Saved %s\n', outPng);