%% plot_medialLateral_yyaxis.m
% Combines the per-facet contact-area bars and the lateral:medial ratio
% line onto a SINGLE axes using two y-axes (left = area, right = ratio).

%% --- Load data -----------------------------------------------------------
csvFile = 'medialLateral_contactArea_20260603_012819.csv';
T = readtable(csvFile);

flex   = T.flexion_deg;          % flexion angles (deg)
latA   = T.lateral_area_mm2;     % lateral facet contact area (mm^2)
medA   = T.medial_area_mm2;      % medial facet contact area (mm^2)
ratio  = T.lat_med_ratio;        % lateral : medial ratio

% Colours
cLat   = [0.8500 0.3250 0.0980]; % orange -> lateral
cMed   = [0      0.4470 0.7410]; % blue   -> medial
cRatio = [0.4660 0.6740 0.1880]; % green  -> ratio (distinct from bars)

%% --- Figure --------------------------------------------------------------
figure('Color','w','Position',[100 100 900 550]);

% --- Left y-axis: grouped bars -------------------------------------------
yyaxis left
b = bar(flex, [latA medA], 0.9, 'grouped');
b(1).FaceColor = cLat;
b(2).FaceColor = cMed;
ylabel('Contact area  (mm^2)');
ax = gca;
ax.YColor = 'k';

% --- Right y-axis: ratio line --------------------------------------------
yyaxis right
plot(flex, ratio, '-o', ...
    'Color', cRatio, ...
    'MarkerFaceColor', cRatio, ...
    'MarkerEdgeColor', cRatio, ...
    'LineWidth', 2, ...
    'MarkerSize', 8);
hold on;
yline(1, 'k--', 'LineWidth', 1);          % "equal" reference at ratio = 1
ylabel('Lateral : Medial ratio');
ax.YColor = cRatio;

%% --- Shared formatting ---------------------------------------------------
xlabel('Flexion angle (deg)');
xticks(flex);
legend({'Lateral facet','Medial facet','Lateral : Medial ratio'}, ...
    'Location','north');
grid on; box on;
set(gca,'FontSize',12);

%% --- Save ---------------------------------------------------------------
exportgraphics(gcf, 'medialLateral_yyaxis.png', 'Resolution', 300);