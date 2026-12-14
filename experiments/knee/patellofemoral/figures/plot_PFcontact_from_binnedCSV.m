% plot_PFcontact_from_binnedCSV.m
% -------------------------------------------------------------------------
% Plots patellofemoral contact area vs knee flexion for all three specimens
% (MMO-09, MMO-10, MMO-11) plus the MEAN, reading everything from the binned
% CSV produced by compute_contactArea_multiSpecimen_allFrames_binned.m.
%
% Expected CSV columns:
%   specimen | flexion_bin_deg | A_mean_mm2 | A_sd_mm2 | nFrames
% The 'specimen' column contains 'MMO-09','MMO-10','MMO-11' and 'MEAN'.
%
% Usage: put the CSV next to this script (or edit csvFile) and run.
% -------------------------------------------------------------------------

clear; clc; close all;

%% ---------------------------- settings ---------------------------------
csvFile = 'PFcontact_binned_tol1.50mm_20260602_171649_allFrames.csv';

% If not found next to the script, fall back to the current folder.
if exist(csvFile,'file') ~= 2
    here = fileparts(mfilename('fullpath'));
    if ~isempty(here) && exist(fullfile(here,csvFile),'file')==2
        csvFile = fullfile(here,csvFile);
    end
end
assert(exist(csvFile,'file')==2, 'CSV not found: %s', csvFile);

specimenOrder = {'MMO-09','MMO-10','MMO-11'};   % drawn in this order
meanLabel     = 'MEAN';

% error band on the MEAN line:
%   'sd'  = +/- 1 standard deviation ACROSS the 3 specimens (biological spread)
%   'none'= no band
bandMode = 'sd';

xCutoff  = 40;                 % cut the x-axis at this flexion (deg)

% literature comparison points: {label, marker, [flex_deg; area_mm2]}
% (only points within xCutoff are drawn). Set litData = {} to omit.
litData = { ...
    'Besier et al. (2005)',        'd', [0 30 60;  210 414 520]; ...
    'Borotikar & Sheehan (2013)',  'p', [40;       228.7];        ...
    'Wang et al. (2023)',          'h', [30 60;    249.3 434.3] };
showLitErr = true;             % draw Borotikar +/-173.6 error bar if present

% shift the binned data x-values (bin CENTRES) so the curve starts at the
% bin's left edge. binWidth=2 => centres are 1,3,5...; binShift=-1 puts the
% first point at 0 deg. Literature points are NOT shifted.
binShift = -1;

% plot style
font.label = 16; font.tick = 14; font.legend = 13;
line.spec  = 2.2; line.mean = 3.2;
mrkSize    = 5;
markers    = {'o','s','^'};

%% ---------------------------- load -------------------------------------
T = readtable(csvFile, 'TextType','string');
% normalise the specimen column to string for comparison
spec = string(T.specimen);

% apply the bin-centre shift to the binned data only (literature uses litData)
T.flexion_bin_deg = T.flexion_bin_deg + binShift;

%% ---------------------------- plot -------------------------------------
fig = figure('Color','w','Position',[100 100 1100 680]);
hold on; grid on; box on;
colors = lines(numel(specimenOrder));

% per-specimen curves
for i = 1:numel(specimenOrder)
    sel = spec == specimenOrder{i};
    if ~any(sel), continue; end
    x = T.flexion_bin_deg(sel);
    y = T.A_mean_mm2(sel);
    [x, ord] = sort(x); y = y(ord);          % ensure ascending flexion
    plot(x, y, '-', 'Marker', markers{min(i,numel(markers))}, ...
        'LineWidth', line.spec, 'MarkerSize', mrkSize, ...
        'Color', colors(i,:), 'MarkerFaceColor', colors(i,:), ...
        'DisplayName', specimenOrder{i});
end

% mean curve (drawn last so it sits on top)
selM = spec == meanLabel;
if any(selM)
    xm = T.flexion_bin_deg(selM);
    ym = T.A_mean_mm2(selM);
    sm = T.A_sd_mm2(selM);                 % across-specimen SD (from the pipeline)
    [xm, ord] = sort(xm); ym = ym(ord); sm = sm(ord);

    if strcmpi(bandMode,'sd')
        sm(~isfinite(sm)) = 0;
        lo = max(ym - sm, 0);              % clamp at 0: contact area can't be negative
        hi = ym + sm;
        xb = [xm; flipud(xm)];
        yb = [lo; flipud(hi)];
        good = isfinite(xb) & isfinite(yb);
        fill(xb(good), yb(good), [0 0 0], ...
            'FaceAlpha', 0.15, 'EdgeColor', 'none', ...
            'DisplayName', '\pm1 SD (between specimens)');
    end

    plot(xm, ym, '-o', 'LineWidth', line.mean, 'MarkerSize', mrkSize, ...
        'Color', [0 0 0], 'MarkerFaceColor', [0 0 0], ...
        'DisplayName', sprintf('MEAN (%d specimens)', numel(specimenOrder)));
end

% literature comparison points (distinct markers, no connecting line)
litColors = [0.85 0.33 0.10; 0.49 0.18 0.56; 0.47 0.67 0.19];   % distinct hues
for i = 1:size(litData,1)
    lab = litData{i,1}; mk = litData{i,2}; pts = litData{i,3};
    fx = pts(1,:); fa = pts(2,:);
    keepL = fx <= xCutoff;
    if ~any(keepL), continue; end
    c = litColors(min(i,size(litColors,1)),:);
    % optional error bar for Borotikar (single point with +/-173.6)
    if showLitErr && contains(lab,'Borotikar')
        errorbar(fx(keepL), fa(keepL), 173.6*ones(1,sum(keepL)), ...
            mk, 'MarkerSize', 11, 'LineWidth', 1.6, 'CapSize', 8, ...
            'Color', c, 'MarkerFaceColor', c, 'DisplayName', lab);
    else
        plot(fx(keepL), fa(keepL), mk, 'MarkerSize', 11, 'LineWidth', 1.6, ...
            'Color', c, 'MarkerFaceColor', c, 'LineStyle','none', ...
            'DisplayName', lab);
    end
end

set(gca, 'FontSize', font.tick, 'LineWidth', 1.2);
xlabel('Knee flexion (deg)', 'FontSize', font.label, 'FontWeight','bold');
ylabel('Patellofemoral contact area (mm^2)', 'FontSize', font.label, 'FontWeight','bold');

% x-axis starts at 0 (0-deg points sit on the axis with the curve starts)
xlim([0, xCutoff]);
inWin = T.flexion_bin_deg <= xCutoff;
yTop  = max(T.A_mean_mm2(inWin & spec~=meanLabel));
if isempty(yTop) || ~isfinite(yTop), yTop = max(T.A_mean_mm2); end
% include literature points (and their error bars) so nothing is clipped
for i = 1:size(litData,1)
    pts = litData{i,3}; fx = pts(1,:); fa = pts(2,:);
    sel = fx <= xCutoff;
    if any(sel)
        topL = max(fa(sel));
        if showLitErr && contains(litData{i,1},'Borotikar'), topL = topL + 173.6; end
        yTop = max(yTop, topL);
    end
end
ylim([0, yTop*1.05]);

legend('Location','northeast', 'Interpreter','tex', 'FontSize', font.legend);

%% ---------------------------- save -------------------------------------
[outDir,base,~] = fileparts(csvFile);
if isempty(outDir), outDir = pwd; end
outPng = fullfile(outDir, [base '_plot.png']);
exportgraphics(fig, outPng, 'Resolution', 300);
fprintf('Figure written: %s\n', outPng);