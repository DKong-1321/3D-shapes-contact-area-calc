% analyse_digitisation_error_excludeRun1.m
% -------------------------------------------------------------------------
% Same as analyse_digitisation_error.m but with run 1 excluded from all
% three analyses (point-level, transform-level, contact-area).
%
% Exclusion is procedural (tracker / setup issue during digitisation
% session 1), not statistical. The 4 remaining sessions (2-5) are treated
% as the independent repeats for error quantification.
%
% Output filenames are suffixed with "_excludeRun1" so the originals are
% not overwritten.
% -------------------------------------------------------------------------

clear; clc; close all;

%% =========================== USER SETTINGS ============================
primaryFile  = 'error.mat';
projectRoot  = project_root();

femurStlPath = 'Femur_Bottom_finalfinal.stl';
tibiaStlPath = 'Tibia_Top_finalfinal.stl';

contactFcn    = @computeContactArea_STS_hybrid;
contactTol_mm = 1.50;
analyticalArea_mm2 = 2880;

% --- runs to exclude (1-based; refers to digitisation-session index) ---
runsToExclude = [1];
suffix        = '_excludeRun1';

% Landmarks to include in the point-level analysis (all 12)
landmarks = {'fl','fm','tl','tm', ...
             'fp1','fp2','fp3','fp4', ...
             'td1','td2','td3','td4'};

trajPerSession = 4;
staticPosition = 1;

opts.viewAzEl     = [30 20];
opts.faceAlpha    = 0.85;
opts.topColor     = [0.85 0.70 0.55];
opts.botColor     = [0.55 0.70 0.85];
opts.contactColor = [0.90 0.20 0.20];
opts.savePngPerRun = true;

xlsxFile = fullfile(projectRoot, sprintf('digitisation_error%s.xlsx', suffix));
if exist(xlsxFile,'file') == 2, delete(xlsxFile); end

%% =============================== LOAD =================================
fprintf('\n=== analyse_digitisation_error (Path A, tol = %.2f mm) ===\n', contactTol_mm);
fprintf('Excluding runs: %s\n', mat2str(runsToExclude));
assert(exist(primaryFile,'file')==2, 'Cannot find %s', primaryFile);
S = load(primaryFile);
fprintf('Loaded %s\n', primaryFile);

try
    addpath(genpath(fullfile(projectRoot, 'external', 'OpticalTracking', 'lib')));
    addpath(genpath(fullfile(projectRoot, 'external', 'OpticalTracking', 'external')));
catch
end

D = S.digitisation;
nRunsAll = numel(D);
fprintf('Found %d digitisations (total in file)\n', nRunsAll);

% Build kept-runs list (original session numbers preserved as labels)
keptRuns = setdiff(1:nRunsAll, runsToExclude, 'stable');
nRuns    = numel(keptRuns);
fprintf('Keeping %d runs: %s\n', nRuns, mat2str(keptRuns));

K = S.kinematics;
trajList = K.trajectories;
nTraj = numel(trajList);
fprintf('Found %d trajectories\n', nTraj);

% Sanity check: trajectory naming pattern (only the kept ones)
expectedStaticsAll = staticPosition + trajPerSession * ((1:nRunsAll)-1);
expectedStatics    = expectedStaticsAll(keptRuns);
fprintf('Static trajectories used: %s\n', mat2str(expectedStatics));
for ri = 1:nRuns
    idx = expectedStatics(ri);
    name = '';
    try, name = char(trajList(idx).LoadingCondition); catch, end
    fprintf('  Kept session %d (orig run %d) -> trajectory %d (%s)\n', ...
        ri, keptRuns(ri), idx, name);
    assert(strcmpi(name, 'Static'), ...
        'Expected trajectory %d to be "Static", got "%s".', idx, name);
end

m_top = stlread(femurStlPath); F_top = m_top.ConnectivityList; V_top = m_top.Points;
m_bot = stlread(tibiaStlPath); F_bot = m_bot.ConnectivityList; V_bot = m_bot.Points;
fprintf('STLs: top %d/%d, bottom %d/%d\n', ...
    size(V_top,1), size(F_top,1), size(V_bot,1), size(F_bot,1));

%% ============= 1. POINT-LEVEL ERROR ===================================
fprintf('\n=== 1. Point-level digitisation error (n=%d sessions) ===\n', nRuns);
nLm = numel(landmarks);

means = nan(nLm, 3, nRuns);
for ri = 1:nRuns
    r_orig = keptRuns(ri);
    T = D(r_orig).trackers;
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

centroids = nan(nLm, 3);
errMag    = nan(nLm, nRuns);
errPerAxis = nan(nLm, 3, nRuns);

for k = 1:nLm
    pts = squeeze(means(k,:,:)).';
    pts_valid = pts(all(~isnan(pts),2),:);
    if size(pts_valid,1) < 2, continue; end
    c = mean(pts_valid,1);
    centroids(k,:) = c;
    for ri = 1:nRuns
        p = squeeze(means(k,:,ri));
        if all(~isnan(p))
            errPerAxis(k,:,ri) = p - c;
            errMag(k,ri) = norm(p - c);
        end
    end
end

lmSummary = table();
for k = 1:nLm
    e = errMag(k,:);
    e = e(~isnan(e));
    if isempty(e), continue; end
    sx = std(squeeze(errPerAxis(k,1,:)), 0, 'omitnan');
    sy = std(squeeze(errPerAxis(k,2,:)), 0, 'omitnan');
    sz = std(squeeze(errPerAxis(k,3,:)), 0, 'omitnan');
    lmSummary = [lmSummary; ...
        table(string(landmarks{k}), numel(e), centroids(k,1), centroids(k,2), centroids(k,3), ...
              mean(e), std(e,0), sqrt(mean(e.^2)), max(e), sx, sy, sz, ...
              'VariableNames', {'landmark','n_runs','centroid_x','centroid_y','centroid_z', ...
              'mean_error_mm','std_error_mm','RMS_error_mm','max_error_mm', ...
              'std_X_mm','std_Y_mm','std_Z_mm'})]; %#ok<AGROW>
end
disp(lmSummary);

allErrs = errMag(:); allErrs = allErrs(~isnan(allErrs));
pooledMean = mean(allErrs);
pooledStd  = std(allErrs,0);
pooledRMS  = sqrt(mean(allErrs.^2));
pooledMax  = max(allErrs);
fprintf('\nPooled across all %d landmarks (n=%d):\n', nLm, numel(allErrs));
fprintf('  mean = %.3f mm   std = %.3f mm   RMS = %.3f mm   max = %.3f mm\n', ...
    pooledMean, pooledStd, pooledRMS, pooledMax);

%% ============= 2. TRANSFORM-LEVEL ERROR ===============================
fprintf('\n=== 2. Transform-level digitisation error (from Static frame-1) ===\n');

femurT = nan(4,4,nRuns);
tibiaT = nan(4,4,nRuns);
for ri = 1:nRuns
    idx = expectedStatics(ri);
    try, femurT(:,:,ri) = trajList(idx).Transform.gTfi(:,:,1); catch, end
    try, tibiaT(:,:,ri) = trajList(idx).Transform.gTti(:,:,1); catch, end
end

trSummary = table();
for boneIdx = 1:2
    if boneIdx == 1, T_all = femurT; boneName = 'femur';
    else,            T_all = tibiaT; boneName = 'tibia'; end

    trans = squeeze(T_all(1:3, 4, :)).';
    meanTrans = mean(trans, 1, 'omitnan');
    transDev  = trans - meanTrans;
    transMag  = sqrt(sum(transDev.^2, 2));

    rotAngleDeg = nan(nRuns,1);
    R_mean = meanRotation(T_all(1:3,1:3,:));
    for ri = 1:nRuns
        R_r = T_all(1:3,1:3,ri);
        if any(~isfinite(R_r(:))), continue; end
        R_rel = R_mean.' * R_r;
        ang = acos(max(-1, min(1, (trace(R_rel) - 1)/2)));
        rotAngleDeg(ri) = rad2deg(ang);
    end

    fprintf('\n  %s:\n', upper(boneName));
    fprintf('  mean translation: [%7.2f %7.2f %7.2f] mm\n', meanTrans);
    for ri = 1:nRuns
        fprintf('   run %d   trans dev [%6.2f %6.2f %6.2f]  mag %.2f mm   rot %.3f deg\n', ...
            keptRuns(ri), transDev(ri,:), transMag(ri), rotAngleDeg(ri));
    end

    for ri = 1:nRuns
        trSummary = [trSummary; ...
            table(string(boneName), keptRuns(ri), ...
                  trans(ri,1), trans(ri,2), trans(ri,3), ...
                  transDev(ri,1), transDev(ri,2), transDev(ri,3), transMag(ri), ...
                  rotAngleDeg(ri), ...
                  'VariableNames', {'bone','run', ...
                  'trans_x','trans_y','trans_z', ...
                  'dev_x','dev_y','dev_z','dev_mag_mm','rot_angle_from_mean_deg'})]; %#ok<AGROW>
    end

    stats_trans_mag = std(transMag,0);
    rms_trans_mag   = sqrt(mean(transMag.^2));
    stats_rot       = std(rotAngleDeg, 0, 'omitnan');
    rms_rot         = sqrt(mean(rotAngleDeg.^2,'omitnan'));
    fprintf('  --> std trans = %.3f mm   RMS trans = %.3f mm   std rot = %.3f deg   RMS rot = %.3f deg\n', ...
        stats_trans_mag, rms_trans_mag, stats_rot, rms_rot);
end

%% ============= 3. CONTACT-AREA-LEVEL ERROR ============================
fprintf('\n=== 3. Contact-area digitisation error (tol = %.2f mm) ===\n', contactTol_mm);
A_per_run = nan(nRuns,1);

V_top_h = [V_top, ones(size(V_top,1),1)].';
V_bot_h = [V_bot, ones(size(V_bot,1),1)].';

for ri = 1:nRuns
    r_orig = keptRuns(ri);
    Tf = femurT(:,:,ri);
    Tt = tibiaT(:,:,ri);
    if any(~isfinite([Tf(:); Tt(:)])), fprintf('  run %d: bad transforms, skipping\n', r_orig); continue; end

    Vt = (Tf * V_top_h).'; Vt = Vt(:,1:3);
    Vb = (Tt * V_bot_h).'; Vb = Vb(:,1:3);

    master = buildBodyStruct(F_top, Vt);
    slave  = buildBodyStruct(F_bot, Vb);

    try, res = contactFcn(master, slave, contactTol_mm);
    catch
        try, res = contactFcn(master, slave, struct('tol', contactTol_mm));
        catch ME, fprintf('  run %d: contact failed: %s\n', r_orig, ME.message); continue; end
    end
    A_r  = pickField(res, {'contactArea','area','A_total','A','contact_area'});
    mask = pickField(res, {'contactMask','mask','contact_mask','inContact','slaveMask','maskSlave'});

    A_per_run(ri) = A_r;
    fprintf('  run %d: A = %.2f mm^2   (%.1f%% of analytical)\n', ...
        r_orig, A_r, 100*A_r/analyticalArea_mm2);

    if opts.savePngPerRun
        fig = figure('Color','w','Name',sprintf('Digit run %d', r_orig), ...
            'Position',[60 60 800 700], 'Visible','off');
        hold on; grid on; axis equal; view(opts.viewAzEl);
        xlabel('X (mm)'); ylabel('Y (mm)'); zlabel('Z (mm)');
        patch('Faces',F_top,'Vertices',Vt,'FaceColor',opts.topColor, ...
            'EdgeColor','none','FaceAlpha',opts.faceAlpha);
        patch('Faces',F_bot,'Vertices',Vb,'FaceColor',opts.botColor, ...
            'EdgeColor','none','FaceAlpha',opts.faceAlpha);
        if (islogical(mask) || isnumeric(mask)) && ~all(isnan(mask(:))) && numel(mask) == size(F_bot,1)
            patch('Faces', F_bot(logical(mask),:), 'Vertices', Vb, ...
                'FaceColor', opts.contactColor, 'EdgeColor','none', 'FaceAlpha',1.0);
        end
        camlight; lighting gouraud;
        title(sprintf('Digitisation run %d   |   tol = %.2f mm   |   A = %.2f mm^2 (%.1f%% of analytical)', ...
            r_orig, contactTol_mm, A_r, 100*A_r/analyticalArea_mm2));
        exportgraphics(fig, fullfile(projectRoot, ...
            sprintf('digitisation_run_%02d_contact%s.png', r_orig, suffix)), 'Resolution', 200);
        close(fig);
    end
end

A_mean    = mean(A_per_run,'omitnan');
A_std     = std(A_per_run,0,'omitnan');
A_devMean = A_per_run - A_mean;
A_devAna  = A_per_run - analyticalArea_mm2;
A_rms_dev_mean = sqrt(mean(A_devMean.^2,'omitnan'));
A_rms_dev_ana  = sqrt(mean(A_devAna.^2,'omitnan'));

fprintf('\nContact area across %d digitisation runs (tol = %.2f mm):\n', nRuns, contactTol_mm);
fprintf('  mean A                  = %.3f mm^2\n', A_mean);
fprintf('  std A (precision)       = %.3f mm^2\n', A_std);
fprintf('  RMS dev from mean       = %.3f mm^2\n', A_rms_dev_mean);
fprintf('  RMS dev from analytical = %.3f mm^2  (analytical = %.0f)\n', A_rms_dev_ana, analyticalArea_mm2);
fprintf('  rel std (precision)     = %.2f %%\n', 100*A_std/A_mean);
fprintf('  bias (mean - analytical) = %.2f mm^2  (%.1f%%)\n', ...
    A_mean - analyticalArea_mm2, 100*(A_mean - analyticalArea_mm2)/analyticalArea_mm2);

caTable = table(keptRuns(:), A_per_run, ...
    repmat(A_mean,nRuns,1), A_devMean, ...
    repmat(analyticalArea_mm2,nRuns,1), A_devAna, ...
    'VariableNames', {'run','area_mm2','mean_of_kept_mm2','dev_from_mean_mm2', ...
    'analytical_mm2','dev_from_analytical_mm2'});

%% =================== PNGS ============================================
fig = figure('Color','w','Position',[60 60 800 500], 'Visible','off');
bar(1:nRuns, A_per_run, 'FaceColor',[0.30 0.50 0.80]); hold on; grid on;
yline(A_mean,'--k','LineWidth',1.2,'DisplayName',sprintf('mean = %.2f mm^2', A_mean));
yline(analyticalArea_mm2,'-r','LineWidth',1.2, ...
    'DisplayName',sprintf('analytical = %.0f mm^2', analyticalArea_mm2));
set(gca, 'XTick', 1:nRuns, ...
    'XTickLabel', arrayfun(@(x) sprintf('run %d', x), keptRuns, 'UniformOutput', false));
xlabel('Digitisation run'); ylabel('Contact area (mm^2)');
title(sprintf('Contact area per digitisation run (tol=%.2f mm; mean %.2f, std %.3f mm^2)   [run %s excluded]', ...
    contactTol_mm, A_mean, A_std, mat2str(runsToExclude)));
legend('Location','best');
exportgraphics(fig, fullfile(projectRoot, sprintf('digitisation_area_per_run%s.png', suffix)), 'Resolution', 200);
close(fig);

% 3D scatter
fig = figure('Color','w','Position',[60 60 1400 900], 'Visible','off');
runCols = lines(nRuns)*0.8 + 0.2;
nCols = 4; nRowsP = ceil(nLm/nCols);
for k = 1:nLm
    subplot(nRowsP, nCols, k); hold on; grid on; axis equal;
    pts = squeeze(means(k,:,:)).';
    c = centroids(k,:);
    if any(isnan(c)), title(sprintf('%s (no data)', landmarks{k})); continue; end
    dev = pts - c;
    for ri = 1:nRuns
        if all(~isnan(dev(ri,:)))
            scatter3(dev(ri,1), dev(ri,2), dev(ri,3), 60, 'filled', ...
                'MarkerFaceColor', runCols(ri,:));
            text(dev(ri,1), dev(ri,2), dev(ri,3), sprintf('  %d', keptRuns(ri)), 'FontSize',8);
        end
    end
    plot3(0,0,0,'k+','MarkerSize',12,'LineWidth',1.5);
    xlabel('dX'); ylabel('dY'); zlabel('dZ');
    e = errMag(k,:); e = e(~isnan(e));
    title(sprintf('%s: RMS %.2f, max %.2f mm', landmarks{k}, sqrt(mean(e.^2)), max(e)));
    view(30,20);
end
sgtitle(sprintf('Per-landmark %d-run digitisation spread (mm from centroid)   [run %s excluded]', ...
    nRuns, mat2str(runsToExclude)));
exportgraphics(fig, fullfile(projectRoot, sprintf('digitisation_point_scatter%s.png', suffix)), 'Resolution', 180);
close(fig);

%% =================== WRITE XLSX ======================================
fprintf('\n=== Writing XLSX (%s) ===\n', xlsxFile);

writetable(lmSummary, xlsxFile, 'Sheet', 'Points');
pooledTable = table(...
    numel(allErrs), pooledMean, pooledStd, pooledRMS, pooledMax, ...
    'VariableNames', {'n_observations','pooled_mean_mm','pooled_std_mm', ...
    'pooled_RMS_mm','pooled_max_mm'});
writetable(pooledTable, xlsxFile, 'Sheet', 'Points', ...
    'WriteMode','append', 'WriteVariableNames', true);

writetable(trSummary, xlsxFile, 'Sheet', 'Transforms');

writetable(caTable, xlsxFile, 'Sheet', 'ContactArea');
caStats = table(contactTol_mm, A_mean, A_std, A_rms_dev_mean, A_rms_dev_ana, ...
    100*A_std/A_mean, A_mean - analyticalArea_mm2, ...
    100*(A_mean - analyticalArea_mm2)/analyticalArea_mm2, ...
    'VariableNames', {'tol_mm','mean_A_mm2','std_A_mm2','RMS_dev_from_mean_mm2', ...
    'RMS_dev_from_analytical_mm2','rel_std_pct','bias_mm2','bias_pct'});
writetable(caStats, xlsxFile, 'Sheet', 'ContactArea', ...
    'WriteMode','append', 'WriteVariableNames', true);

summaryRow = table( ...
    nRuns, contactTol_mm, ...
    pooledMean, pooledStd, pooledRMS, pooledMax, ...
    A_mean, A_std, A_rms_dev_mean, ...
    analyticalArea_mm2, ...
    A_mean - analyticalArea_mm2, ...
    100*(A_mean - analyticalArea_mm2)/analyticalArea_mm2, ...
    A_rms_dev_ana, ...
    'VariableNames', {'n_runs','tol_mm', ...
    'point_pooled_mean_mm','point_pooled_std_mm','point_pooled_RMS_mm','point_pooled_max_mm', ...
    'contact_mean_mm2','contact_std_mm2','contact_RMS_dev_from_mean_mm2', ...
    'analytical_mm2','bias_mm2','bias_pct','contact_RMS_dev_from_analytical_mm2'});
writetable(summaryRow, xlsxFile, 'Sheet', 'Summary');

% Self-describing exclusion record
exclusionT = table( ...
    {'runs_excluded'; 'rationale'; 'date'}, ...
    {mat2str(runsToExclude); ...
     'Procedural exclusion: tracker / setup issue during the excluded session.'; ...
     datestr(now,'yyyy-mm-dd HH:MM:SS')}, ...
    'VariableNames', {'field','value'});
writetable(exclusionT, xlsxFile, 'Sheet', 'Exclusion');

fprintf('Done.\n');

%% =======================================================================
function R_mean = meanRotation(R_stack)
M = mean(R_stack, 3, 'omitnan');
[U,~,V] = svd(M);
R_mean = U * diag([1 1 sign(det(U*V'))]) * V';
end

function v = pickField(s, candidates)
v = nan;
for i = 1:numel(candidates)
    if isfield(s, candidates{i})
        v = s.(candidates{i}); return;
    end
end
end