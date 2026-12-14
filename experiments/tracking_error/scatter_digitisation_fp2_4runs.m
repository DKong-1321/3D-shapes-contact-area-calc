% scatter_digitisation_fp2_4runs.m
% -------------------------------------------------------------------------
% Point-level digitisation scatter for the fp2 landmark only.
% Run 1 excluded (procedural) -> sessions 2-5 only.
% Each coloured point is one session's deviation from fp2's mean position;
% the black cross marks the mean (origin). No RMS in the title.
%
% Output: digitisation_point_scatter_fp2_4runs.png
% -------------------------------------------------------------------------

clear; clc; close all;

%% =========================== USER SETTINGS ============================
primaryFile = 'error.mat';
projectRoot = project_root();

targetLm      = 'fp2';      % landmark to plot
runsToExclude = [1];        % procedural exclusion
opts.viewAzEl = [30 20];
fs = 2;

%% =============================== LOAD =================================
fprintf('\n=== Digitisation point scatter (%s, run 1 excluded) ===\n', targetLm);
assert(exist(primaryFile,'file')==2, 'Cannot find %s', primaryFile);
S = load(primaryFile);
D = S.digitisation;
nRunsAll = numel(D);

keptRuns = setdiff(1:nRunsAll, runsToExclude, 'stable');
nRuns    = numel(keptRuns);
fprintf('Keeping %d runs: %s\n', nRuns, mat2str(keptRuns));

%% ===================== GATHER SESSION-MEAN POSITIONS ==================
pos = nan(nRuns, 3);
for ri = 1:nRuns
    r = keptRuns(ri);
    T = D(r).trackers;
    for j = 1:size(T,2)
        try
            tr = T(1,j);
            if strcmpi(char(tr.Landmark), targetLm)
                P = [tr.Tx tr.Ty tr.Tz];
                P = P(all(~isnan(P),2),:);
                if ~isempty(P)
                    pos(ri,:) = mean(P,1);
                end
                break;
            end
        catch
        end
    end
end

valid = all(~isnan(pos),2);
assert(sum(valid) >= 2, 'Not enough valid sessions for %s.', targetLm);
c   = mean(pos(valid,:),1);          % mean position across sessions
dev = pos - c;                       % deviation from centroid

%% =========================== SCATTER PLOT ============================
fig = figure('Color','w','Position',[60 60 700 650]);
runCols = lines(nRuns)*0.8 + 0.2;
hold on; grid on; axis equal;

for ri = 1:nRuns
    if valid(ri)
        scatter3(dev(ri,1), dev(ri,2), dev(ri,3), 80, 'filled', ...
            'MarkerFaceColor', runCols(ri,:));
        text(dev(ri,1), dev(ri,2), dev(ri,3), sprintf('  %d', keptRuns(ri)), 'FontSize', 9*fs);
    end
end

plot3(0, 0, 0, 'k+', 'MarkerSize', 16, 'LineWidth', 2.0);

xlabel('dX (mm)', 'FontSize', 10*fs);
ylabel('dY (mm)', 'FontSize', 10*fs);
zlabel('dZ (mm)', 'FontSize', 10*fs);
ax = gca;
ax.XAxis.FontSize = 9*fs;
ax.YAxis.FontSize = 9*fs;
ax.ZAxis.FontSize = 9*fs;

title(targetLm, 'FontSize', 12*fs);     % no RMS in heading
view(opts.viewAzEl);

exportgraphics(fig, fullfile(projectRoot, 'digitisation_point_scatter_fp2_4runs.png'), ...
    'Resolution', 200);
fprintf('Saved: digitisation_point_scatter_fp2_4runs.png\n');
fprintf('Done.\n');