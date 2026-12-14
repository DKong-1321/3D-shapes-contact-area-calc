% scatter_digitisation_top4_4runs.m
% -------------------------------------------------------------------------
% Point-level digitisation scatter for the FOUR highest-spread landmarks.
% Run 1 excluded (procedural) -> sessions 2-5 only.
% Each coloured point is one session's deviation from that landmark's mean
% position; the black cross marks the mean (origin). No RMS in the titles.
%
% Output: digitisation_point_scatter_top4_4runs.png
% -------------------------------------------------------------------------

clear; clc; close all;

%% =========================== USER SETTINGS ============================
primaryFile = 'error.mat';
projectRoot = project_root();

landmarks = {'fl','fm','tl','tm', ...
             'fp1','fp2','fp3','fp4', ...
             'td1','td2','td3','td4'};

runsToExclude = [1];        % procedural exclusion
opts.viewAzEl = [30 20];
fs = 2;                   % text scale factor

%% =============================== LOAD =================================
fprintf('\n=== Digitisation point scatter (top 4, run 1 excluded) ===\n');
assert(exist(primaryFile,'file')==2, 'Cannot find %s', primaryFile);
S = load(primaryFile);
D = S.digitisation;
nRunsAll = numel(D);

keptRuns = setdiff(1:nRunsAll, runsToExclude, 'stable');
nRuns    = numel(keptRuns);
fprintf('Keeping %d runs: %s\n', nRuns, mat2str(keptRuns));

nLm = numel(landmarks);

%% ===================== GATHER SESSION-MEAN POSITIONS ==================
% means(k,:,ri) = mean digitised XYZ of landmark k in kept-session ri
means = nan(nLm, 3, nRuns);
for ri = 1:nRuns
    r = keptRuns(ri);
    T = D(r).trackers;
    for k = 1:nLm
        code = landmarks{k};
        for j = 1:size(T,2)
            try
                tr = T(1,j);
                if strcmpi(char(tr.Landmark), code)
                    P = [tr.Tx tr.Ty tr.Tz];
                    P = P(all(~isnan(P),2),:);
                    if ~isempty(P)
                        means(k,:,ri) = mean(P,1);
                    end
                    break;
                end
            catch
            end
        end
    end
end

%% ===================== CENTROID + DEVIATIONS ==========================
centroids = nan(nLm, 3);
errMag    = nan(nLm, nRuns);
for k = 1:nLm
    pts = squeeze(means(k,:,:)).';
    pts_valid = pts(all(~isnan(pts),2),:);
    if size(pts_valid,1) < 2, continue; end
    c = mean(pts_valid,1);
    centroids(k,:) = c;
    for ri = 1:nRuns
        p = squeeze(means(k,:,ri));
        if all(~isnan(p))
            errMag(k,ri) = norm(p - c);
        end
    end
end

%% ===================== PICK TOP 4 BY RMS ==============================
rmsPerLm = nan(nLm,1);
for k = 1:nLm
    e = errMag(k,:); e = e(~isnan(e));
    if ~isempty(e), rmsPerLm(k) = sqrt(mean(e.^2)); end
end
[~, order] = sort(rmsPerLm, 'descend', 'MissingPlacement','last');
topK = order(1:min(4,nLm));

%% =========================== SCATTER PLOT ============================
fig = figure('Color','w','Position',[40 40 1200 1000]);
runCols = lines(nRuns)*0.8 + 0.2;
nCols = 2; nRowsP = 2;

for kk = 1:numel(topK)
    k  = topK(kk);
    ax = subplot(nRowsP, nCols, kk); hold on; grid on; axis equal;

    outer = ax.OuterPosition;
    ax.Position = [outer(1)+0.01, outer(2)+0.01, outer(3)-0.02, outer(4)-0.02];

    pts = squeeze(means(k,:,:)).';
    c   = centroids(k,:);
    if any(isnan(c))
        title(sprintf('%s (no data)', landmarks{k}), 'FontSize', 11*fs);
        continue;
    end
    dev = pts - c;

    for ri = 1:nRuns
        if all(~isnan(dev(ri,:)))
            scatter3(dev(ri,1), dev(ri,2), dev(ri,3), 55, 'filled', ...
                'MarkerFaceColor', runCols(ri,:));
            text(dev(ri,1), dev(ri,2), dev(ri,3), sprintf('  %d', keptRuns(ri)), 'FontSize', 8*fs);
        end
    end

    plot3(0, 0, 0, 'k+', 'MarkerSize', 14, 'LineWidth', 1.8);

    xlabel('dX (mm)', 'FontSize', 9*fs);
    ylabel('dY (mm)', 'FontSize', 9*fs);
    zlabel('dZ (mm)', 'FontSize', 9*fs);
    ax.XAxis.FontSize = 8*fs;
    ax.YAxis.FontSize = 8*fs;
    ax.ZAxis.FontSize = 8*fs;

    title(landmarks{k}, 'FontSize', 11*fs);   % no RMS in heading
    view(opts.viewAzEl);
end

exportgraphics(fig, fullfile(projectRoot, 'digitisation_point_scatter_top4_4runs.png'), ...
    'Resolution', 180);
fprintf('Saved: digitisation_point_scatter_top4_4runs.png\n');
fprintf('Done.\n');