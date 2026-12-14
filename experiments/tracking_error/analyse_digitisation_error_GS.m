% analyse_digitisation_error_GS.m
% -------------------------------------------------------------------------
% Digitisation-error pipeline for error.mat, run 1 excluded (procedural:
% tracker / setup issue during session 1). Sessions 2-5 are the 4 analysed
% repeats.
%
% THREE ANALYSES:
%   1. POINT-LEVEL  - per-landmark XYZ spread of the digitised positions
%                     across the kept sessions (between-session repeatability).
%   2. POSE-LEVEL   - per-axis patellofemoral angle repeatability via the
%                     Grood & Suntay joint coordinate system:
%                       flexion, medial rotation, lateral tilt (degrees)
%                       + translations (medial shift, anterior, superior).
%                     NOTE: in this dataset the patella surrogate (second
%                     body) is tracked in the pipeline under the "tibia"
%                     label, so fTt / gTti are the populated transforms and
%                     the tibiofemoral branch of grood_and_suntay is used.
%                     The geometry is identical; only the internal naming
%                     differs. Outputs are reported here under the patella
%                     terms (flexion / medial_rotation / lateral_tilt /
%                     medial_shift / anterior / superior).
%   3. CONTACT-AREA - contact area per session; precision (std), bias vs the
%                     analytical reference, and 95% CI (t-multiplier).
%
% All pose / contact transforms use frame 1 of each session's Static
% trajectory (the composed pipeline transform that aligns the STLs), NOT
% the raw digitisation-step transforms. Pose angles are averaged over the
% static hold of each session for stability.
%
% Requires on path (in external/OpticalTracking/lib, package +Knee):
%   Knee.grood_and_suntay, rotationsAndTranslations, ucross
%
% Output: digitisation_error_GS.xlsx  (Points, Angles, ContactArea, Summary,
%         Exclusion) + the usual PNGs.
% -------------------------------------------------------------------------

clear; clc; close all;

%% =========================== USER SETTINGS ============================
primaryFile  = 'error.mat';
projectRoot  = project_root();

femurStlPath = 'Femur_Bottom_finalfinal.stl';
tibiaStlPath = 'Tibia_Top_finalfinal.stl';   % == patella surrogate (second body)

contactFcn    = @computeContactArea_STS_hybrid;
contactTol_mm = 1.50;
analyticalArea_mm2 = 2880;

% --- procedural exclusion (1-based digitisation-session index) ---
runsToExclude = [1];
suffix        = '_GS';

% --- specimen side: flips medial_rotation / lateral_tilt sign if wrong ---
rightKnee = true;     % <-- SET to match your model's represented side

% Landmarks for the point-level analysis (all 12)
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

% Output column names (reported as PATELLA terms, even though computed via
% the tibiofemoral branch). Order matches the tibiofemoral output mapping:
%   tf.flexion  -> flexion
%   tf.varus    -> medial_rotation
%   tf.external -> lateral_tilt
%   tf.lateral  -> medial_shift
%   tf.anterior -> anterior
%   tf.superior -> superior
angNames = {'flexion','medial_rotation','lateral_tilt'};
traNames = {'medial_shift','anterior','superior'};

xlsxFile = fullfile(projectRoot, sprintf('digitisation_error%s.xlsx', suffix));
if exist(xlsxFile,'file') == 2, delete(xlsxFile); end

%% =============================== LOAD =================================
fprintf('\n=== analyse_digitisation_error_GS (tol = %.2f mm) ===\n', contactTol_mm);
fprintf('Excluding runs: %s   |   rightKnee = %d\n', mat2str(runsToExclude), rightKnee);
assert(exist(primaryFile,'file')==2, 'Cannot find %s', primaryFile);
S = load(primaryFile);
fprintf('Loaded %s\n', primaryFile);

try
    addpath(genpath(fullfile(projectRoot, 'external', 'OpticalTracking', 'lib')));
    addpath(genpath(fullfile(projectRoot, 'external', 'OpticalTracking', 'external')));
catch
end

% Grood-Suntay lives in the +Knee package; check it is reachable
assert(~isempty(which('Knee.grood_and_suntay')), ...
    'Knee.grood_and_suntay not found - check lib/JCS is on the path.');
assert(~isempty(which('rotationsAndTranslations')), ...
    'rotationsAndTranslations not on path.');

D = S.digitisation;
nRunsAll = numel(D);
fprintf('Found %d digitisations (total in file)\n', nRunsAll);

keptRuns = setdiff(1:nRunsAll, runsToExclude, 'stable');
nRuns    = numel(keptRuns);
fprintf('Keeping %d runs: %s\n', nRuns, mat2str(keptRuns));

K = S.kinematics;
trajList = K.trajectories;
nTraj = numel(trajList);
fprintf('Found %d trajectories\n', nTraj);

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
                        means(k,:,ri) = mean(P,1);   % average the ~18 held frames
                    end
                    break;
                end
            catch
            end
        end
    end
end

centroids  = nan(nLm, 3);
errMag     = nan(nLm, nRuns);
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

%% ============= 2. POSE-LEVEL ERROR (Grood & Suntay) ===================
% Second body is tracked as "tibia" in this dataset, so fTt / gTti are the
% populated transforms; the tibiofemoral branch is used and its outputs are
% relabelled to the patella terms. The whole Static trajectory is passed and
% angles are averaged over the static hold for each session.
fprintf('\n=== 2. Pose-level error: Grood-Suntay angles (via tibia path) ===\n');

% Keep femur / second-body global transforms (frame 1) for the contact section
femurT = nan(4,4,nRuns);
pateT  = nan(4,4,nRuns);     % "tibia" body == patella surrogate

gsAng = nan(nRuns, 3);       % flexion, medial_rotation, lateral_tilt
gsTra = nan(nRuns, 3);       % medial_shift, anterior, superior

for ri = 1:nRuns
    idx = expectedStatics(ri);
    T   = trajList(idx).Transform;

    fTt  = T.fTt;            % 4x4xN  (femur -> tibia/patella surrogate)
    gTfi = T.gTfi;           % 4x4xN
    gTti = T.gTti;           % 4x4xN

    % store frame-1 globals for the contact-area section
    femurT(:,:,ri) = gTfi(:,:,1);
    pateT(:,:,ri)  = gTti(:,:,1);

    if isempty(fTt) || isempty(gTti)
        fprintf('  session %d (run %d): no second-body transform, skipping angles\n', ...
            ri, keptRuns(ri));
        continue;
    end

    % Build bone objects as 3xN stacks, exactly as calculate_transforms does
    femur = struct();
    femur.i = squeeze(gTfi(1:3,1,:));
    femur.j = squeeze(gTfi(1:3,2,:));
    femur.k = squeeze(gTfi(1:3,3,:));
    femur.origin = squeeze(gTfi(1:3,4,:));

    tibia = struct();
    tibia.i = squeeze(gTti(1:3,1,:));
    tibia.j = squeeze(gTti(1:3,2,:));
    tibia.k = squeeze(gTti(1:3,3,:));
    tibia.origin = squeeze(gTti(1:3,4,:));

    try
        % tibiofemoral is the FIRST output; pass fTt, leave patella args empty
        [tf, ~] = Knee.grood_and_suntay(femur, tibia, [], fTt, [], rightKnee);
        % Relabel tibiofemoral outputs to patella terms (see header note)
        gsAng(ri,:) = [mean(tf.flexion, 'omitnan'), ...   % -> flexion
                       mean(tf.varus,   'omitnan'), ...   % -> medial_rotation
                       mean(tf.external,'omitnan')];      % -> lateral_tilt
        gsTra(ri,:) = [mean(tf.lateral, 'omitnan'), ...   % -> medial_shift
                       mean(tf.anterior,'omitnan'), ...   % -> anterior
                       mean(tf.superior,'omitnan')];      % -> superior
    catch ME
        fprintf('  session %d (run %d): grood_and_suntay failed: %s\n', ...
            ri, keptRuns(ri), ME.message);
    end
end

% Per-axis deviation statistics (ordinary mean / std / RMS) -------------
angMean = mean(gsAng, 1, 'omitnan');
angDev  = gsAng - angMean;
angStd  = std(gsAng, 0, 1, 'omitnan');
angRMS  = sqrt(mean(angDev.^2, 1, 'omitnan'));

traMean = mean(gsTra, 1, 'omitnan');
traDev  = gsTra - traMean;
traStd  = std(gsTra, 0, 1, 'omitnan');
traRMS  = sqrt(mean(traDev.^2, 1, 'omitnan'));

fprintf('\n  Patellofemoral ANGLE repeatability (deg):\n');
for a = 1:3
    fprintf('   %-16s mean %8.3f   std %.3f   RMS %.3f\n', ...
        angNames{a}, angMean(a), angStd(a), angRMS(a));
end
fprintf('  Patellofemoral TRANSLATION repeatability (mm):\n');
for a = 1:3
    fprintf('   %-16s mean %8.3f   std %.3f   RMS %.3f\n', ...
        traNames{a}, traMean(a), traStd(a), traRMS(a));
end

% Per-session table for the xlsx
angTable = table();
for ri = 1:nRuns
    angTable = [angTable; ...
        table(keptRuns(ri), ...
              gsAng(ri,1), gsAng(ri,2), gsAng(ri,3), ...
              angDev(ri,1), angDev(ri,2), angDev(ri,3), ...
              gsTra(ri,1), gsTra(ri,2), gsTra(ri,3), ...
              traDev(ri,1), traDev(ri,2), traDev(ri,3), ...
              'VariableNames', {'run', ...
              'flexion_deg','medial_rotation_deg','lateral_tilt_deg', ...
              'flexion_dev_deg','medial_rotation_dev_deg','lateral_tilt_dev_deg', ...
              'medial_shift_mm','anterior_mm','superior_mm', ...
              'medial_shift_dev_mm','anterior_dev_mm','superior_dev_mm'})]; %#ok<AGROW>
end

angStatsTable = table( ...
    angNames(:), angMean(:), angStd(:), angRMS(:), ...
    'VariableNames', {'angle','mean_deg','std_deg','RMS_dev_deg'});
traStatsTable = table( ...
    traNames(:), traMean(:), traStd(:), traRMS(:), ...
    'VariableNames', {'translation','mean_mm','std_mm','RMS_dev_mm'});

%% ============= 3. CONTACT-AREA-LEVEL ERROR ============================
fprintf('\n=== 3. Contact-area digitisation error (tol = %.2f mm) ===\n', contactTol_mm);
A_per_run = nan(nRuns,1);

V_top_h = [V_top, ones(size(V_top,1),1)].';
V_bot_h = [V_bot, ones(size(V_bot,1),1)].';

for ri = 1:nRuns
    r_orig = keptRuns(ri);
    Tf = femurT(:,:,ri);
    Tt = pateT(:,:,ri);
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

% 95% CI on the contact area from the n-sample (t-multiplier) -----------
nValidA = sum(~isnan(A_per_run));
if nValidA >= 2
    tmult   = tinv(0.975, nValidA - 1);     % e.g. n=4 -> t_3 ~ 3.18
    ci_half = tmult * A_std;
else
    tmult = NaN; ci_half = NaN;
end

fprintf('\nContact area across %d digitisation runs (tol = %.2f mm):\n', nRuns, contactTol_mm);
fprintf('  mean A                  = %.3f mm^2\n', A_mean);
fprintf('  std A (precision)       = %.3f mm^2\n', A_std);
fprintf('  RMS dev from mean       = %.3f mm^2\n', A_rms_dev_mean);
fprintf('  RMS dev from analytical = %.3f mm^2  (analytical = %.0f)\n', A_rms_dev_ana, analyticalArea_mm2);
fprintf('  rel std (precision)     = %.2f %%\n', 100*A_std/A_mean);
fprintf('  bias (mean - analytical)= %.2f mm^2  (%.1f%%)\n', ...
    A_mean - analyticalArea_mm2, 100*(A_mean - analyticalArea_mm2)/analyticalArea_mm2);
fprintf('  95%% CI (n=%d, t=%.3f)    = %.2f +/- %.2f mm^2  [%.2f, %.2f]\n', ...
    nValidA, tmult, A_mean, ci_half, A_mean-ci_half, A_mean+ci_half);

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

% 3D scatter (deviation from centroid)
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
    title(sprintf('%s: RMS %.2f mm', landmarks{k}, sqrt(mean(e.^2))));
    view(30,20);
end
sgtitle(sprintf('Per-landmark %d-run digitisation spread (mm from centroid)   [run %s excluded]', ...
    nRuns, mat2str(runsToExclude)));
exportgraphics(fig, fullfile(projectRoot, sprintf('digitisation_point_scatter%s.png', suffix)), 'Resolution', 180);
close(fig);

% Per-axis angle deviation bar chart
fig = figure('Color','w','Position',[60 60 800 500], 'Visible','off');
bar(categorical(angNames, angNames), angRMS, 'FaceColor',[0.45 0.65 0.45]); grid on;
ylabel('RMS deviation from mean (deg)');
title(sprintf('Patellofemoral angle repeatability across %d sessions [run %s excluded]', ...
    nRuns, mat2str(runsToExclude)));
exportgraphics(fig, fullfile(projectRoot, sprintf('digitisation_angle_RMS%s.png', suffix)), 'Resolution', 180);
close(fig);

%% =================== WRITE XLSX ======================================
fprintf('\n=== Writing XLSX (%s) ===\n', xlsxFile);

% Points sheet
writetable(lmSummary, xlsxFile, 'Sheet', 'Points');
pooledTable = table(...
    numel(allErrs), pooledMean, pooledStd, pooledRMS, pooledMax, ...
    'VariableNames', {'n_observations','pooled_mean_mm','pooled_std_mm', ...
    'pooled_RMS_mm','pooled_max_mm'});
writetable(pooledTable, xlsxFile, 'Sheet', 'Points', ...
    'WriteMode','append', 'WriteVariableNames', true);

% Angles sheet (per-session, then per-axis summaries)
writetable(angTable, xlsxFile, 'Sheet', 'Angles');
writetable(angStatsTable, xlsxFile, 'Sheet', 'Angles', ...
    'WriteMode','append', 'WriteVariableNames', true);
writetable(traStatsTable, xlsxFile, 'Sheet', 'Angles', ...
    'WriteMode','append', 'WriteVariableNames', true);

% ContactArea sheet
writetable(caTable, xlsxFile, 'Sheet', 'ContactArea');
caStats = table(contactTol_mm, A_mean, A_std, A_rms_dev_mean, A_rms_dev_ana, ...
    100*A_std/A_mean, A_mean - analyticalArea_mm2, ...
    100*(A_mean - analyticalArea_mm2)/analyticalArea_mm2, ...
    nValidA, tmult, ci_half, ...
    'VariableNames', {'tol_mm','mean_A_mm2','std_A_mm2','RMS_dev_from_mean_mm2', ...
    'RMS_dev_from_analytical_mm2','rel_std_pct','bias_mm2','bias_pct', ...
    'n','t_mult','ci95_halfwidth_mm2'});
writetable(caStats, xlsxFile, 'Sheet', 'ContactArea', ...
    'WriteMode','append', 'WriteVariableNames', true);

% Summary sheet
summaryRow = table( ...
    nRuns, contactTol_mm, ...
    pooledMean, pooledStd, pooledRMS, pooledMax, ...
    angRMS(1), angRMS(2), angRMS(3), ...
    traRMS(1), traRMS(2), traRMS(3), ...
    A_mean, A_std, A_rms_dev_mean, ...
    analyticalArea_mm2, A_mean - analyticalArea_mm2, ...
    100*(A_mean - analyticalArea_mm2)/analyticalArea_mm2, ...
    A_rms_dev_ana, ci_half, ...
    'VariableNames', {'n_runs','tol_mm', ...
    'point_pooled_mean_mm','point_pooled_std_mm','point_pooled_RMS_mm','point_pooled_max_mm', ...
    'flexion_RMS_deg','medial_rotation_RMS_deg','lateral_tilt_RMS_deg', ...
    'medial_shift_RMS_mm','anterior_RMS_mm','superior_RMS_mm', ...
    'contact_mean_mm2','contact_std_mm2','contact_RMS_dev_from_mean_mm2', ...
    'analytical_mm2','bias_mm2','bias_pct','contact_RMS_dev_from_analytical_mm2', ...
    'contact_ci95_halfwidth_mm2'});
writetable(summaryRow, xlsxFile, 'Sheet', 'Summary');

% Exclusion record
exclusionT = table( ...
    {'runs_excluded'; 'rationale'; 'right_knee'; 'angle_path'; 'date'}, ...
    {mat2str(runsToExclude); ...
     'Procedural exclusion: tracker / setup issue during the excluded session.'; ...
     mat2str(rightKnee); ...
     'Second body tracked as tibia; tibiofemoral branch used, relabelled to patella terms.'; ...
     datestr(now,'yyyy-mm-dd HH:MM:SS')}, ...
    'VariableNames', {'field','value'});
writetable(exclusionT, xlsxFile, 'Sheet', 'Exclusion');

fprintf('Done.\n');

%% =======================================================================
function v = pickField(s, candidates)
v = nan;
for i = 1:numel(candidates)
    if isfield(s, candidates{i})
        v = s.(candidates{i}); return;
    end
end
end