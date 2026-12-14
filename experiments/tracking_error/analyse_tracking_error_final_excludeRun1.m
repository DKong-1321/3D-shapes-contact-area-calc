% analyse_tracking_error_final_excludeRun1.m
% -------------------------------------------------------------------------
% Same as analyse_tracking_error_final.m but with run 1 of EACH condition
% excluded from all error statistics (sigma_within, sigma_between,
% RMSE_total, mean_A).
%
% Exclusion is procedural (tracker / setup issue identified in session 1),
% not statistical. The 4 remaining reps per condition are treated as the
% independent repeats for tracking-error quantification.
%
% Visualisation step (PNG per trajectory) still runs over all 20 traj's
% by default so you can still inspect what run 1 looked like - flip
% `skipExcludedInViz` to true to skip them entirely.
%
% Output filenames are suffixed "_excludeRun1" so originals aren't
% overwritten.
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

% --- runs to exclude per condition (1-based; rep index within each condition) ---
runsToExclude     = [1];
suffix            = '_excludeRun1';
skipExcludedInViz = false;   % set true to also skip the per-traj PNG for excluded reps

% Speed
frameStep   = 1;
opts.transformMaxTrans   = 5e3;
opts.rotOrthogonalityTol = 0.05;

% Visualisation toggle (set false if PNGs already generated)
opts.runVisualisation = true;
opts.viewAzEl     = [30 20];
opts.topColor     = [0.85 0.70 0.55];
opts.botColor     = [0.55 0.70 0.85];
opts.contactColor = [0.90 0.20 0.20];

conditions = {'Static', 'forward_backwards', 'side_to_side', 'up_down'};
repColors  = lines(8);

xlsxFile = fullfile(projectRoot, sprintf('optical_tracking_error%s.xlsx', suffix));
if exist(xlsxFile,'file') == 2, delete(xlsxFile); end

%% =============================== LOAD =================================
fprintf('\n=== analyse_tracking_error_final (excluding rep %s) ===\n', mat2str(runsToExclude));
assert(exist(primaryFile,'file')==2, 'Cannot find %s', primaryFile);
S = load(primaryFile);
K = S.kinematics;
fprintf('Loaded %s\n', primaryFile);

try
    addpath(genpath(fullfile(projectRoot, 'external', 'OpticalTracking', 'lib')));
    addpath(genpath(fullfile(projectRoot, 'external', 'OpticalTracking', 'external')));
catch
end

fcnName = func2str(contactFcn);
assert(exist(fcnName,'file')==2, 'Contact function "%s" not on path.', fcnName);

m_top = stlread(femurStlPath); F_top = m_top.ConnectivityList; V_top = m_top.Points;
m_bot = stlread(tibiaStlPath); F_bot = m_bot.ConnectivityList; V_bot = m_bot.Points;
fprintf('STLs: top %d/%d, bottom %d/%d\n', ...
    size(V_top,1), size(F_top,1), size(V_bot,1), size(F_bot,1));

trajList = K.trajectories;
nTraj    = numel(trajList);
trajNames = strings(nTraj,1);
for t = 1:nTraj
    try, trajNames(t) = string(trajList(t).LoadingCondition); catch, end
end

V_top_h = [V_top, ones(size(V_top,1),1)].';
V_bot_h = [V_bot, ones(size(V_bot,1),1)].';

% Helper: for each trajectory index t, find which rep-index within its condition it is.
% This lets us decide whether t is one of the runs we want to exclude.
trajRepIdx = nan(nTraj,1);
for c = 1:numel(conditions)
    idx = find(strcmp(trajNames, conditions{c}));
    for j = 1:numel(idx)
        trajRepIdx(idx(j)) = j;
    end
end
isExcludedTraj = ismember(trajRepIdx, runsToExclude);

%% =================== TRAJECTORY INVENTORY =============================
fprintf('\n=== TRAJECTORY INVENTORY ===\n');
for t = 1:nTraj
    tag = '';
    if isExcludedTraj(t), tag = '  [EXCLUDED FROM STATS]'; end
    fprintf('  [%2d] %-25s  rep %d   %4d frames%s\n', t, char(trajNames(t)), ...
        trajRepIdx(t), size(trajList(t).Transform.gTfi, 3), tag);
end

%% =================== PER-TRAJECTORY VISUALISATION =====================
if opts.runVisualisation
    fprintf('\n=== Per-trajectory visualisation ===\n');
    for t = 1:nTraj
        if skipExcludedInViz && isExcludedTraj(t)
            fprintf('Traj %2d (rep %d, excluded) -> skipping viz\n', t, trajRepIdx(t));
            continue;
        end
        name = char(trajNames(t));
        gTfi = trajList(t).Transform.gTfi;
        gTti = trajList(t).Transform.gTti;
        nF = size(gTfi,3);
        if nF < 3, continue; end

        pickFrames = unique([1, round(nF/2), nF]);
        nPick = numel(pickFrames);

        fig = figure('Color','w','Position',[60 60 1500 500], ...
            'Name', sprintf('Traj %d: %s', t, name), 'Visible','off');
        if isExcludedTraj(t)
            sgtitle(sprintf('Trajectory %d: %s  (%d frames)   [REP %d - EXCLUDED FROM STATS]', ...
                t, name, nF, trajRepIdx(t)), 'Interpreter','none');
        else
            sgtitle(sprintf('Trajectory %d: %s  (%d frames)', t, name, nF), ...
                'Interpreter','none');
        end

        fprintf('Traj %2d (%s, rep %d):\n', t, name, trajRepIdx(t));

        for p = 1:nPick
            fr = pickFrames(p);
            T_top = gTfi(:,:,fr);
            T_bot = gTti(:,:,fr);
            validT = isValidTransform(T_top, opts);
            validB = isValidTransform(T_bot, opts);

            subplot(1, nPick, p);
            hold on; grid on; axis equal; view(opts.viewAzEl);
            xlabel('X (mm)'); ylabel('Y (mm)'); zlabel('Z (mm)');

            if ~validT || ~validB
                title(sprintf('Frame %d - TRACKER LOST', fr), 'Color','r');
                fprintf('  Frame %4d: tracker lost\n', fr);
                continue;
            end

            Vt = (T_top * V_top_h).'; Vt = Vt(:,1:3);
            Vb = (T_bot * V_bot_h).'; Vb = Vb(:,1:3);

            patch('Faces',F_top,'Vertices',Vt,'FaceColor',opts.topColor, ...
                'EdgeColor','none','FaceAlpha',0.65);
            patch('Faces',F_bot,'Vertices',Vb,'FaceColor',opts.botColor, ...
                'EdgeColor','none','FaceAlpha',0.65);

            A_k = NaN;
            try
                master = buildBodyStruct(F_top, Vt);
                slave  = buildBodyStruct(F_bot, Vb);
                try, res = contactFcn(master, slave, contactTol_mm);
                catch, res = contactFcn(master, slave, struct('tol', contactTol_mm));
                end
                A_k  = pickField(res, {'contactArea','area','A_total','A','contact_area'});
                mask = pickField(res, {'contactMask','mask','contact_mask','inContact','slaveMask'});
                if (islogical(mask) || isnumeric(mask)) && ~all(isnan(mask(:))) && numel(mask) == size(F_bot,1)
                    patch('Faces', F_bot(logical(mask),:), 'Vertices', Vb, ...
                        'FaceColor', opts.contactColor, 'EdgeColor','none', 'FaceAlpha',1.0);
                end
            catch
            end

            sample = randperm(size(Vt,1), min(300, size(Vt,1)));
            kdb = KDTreeSearcher(Vb);
            [~, d] = knnsearch(kdb, Vt(sample,:));

            camlight; lighting gouraud;
            title({sprintf('Frame %d / %d', fr, nF), ...
                sprintf('A = %.1f mm^2,  gap min %.2f / med %.2f mm', ...
                A_k, min(d), median(d))});

            fprintf('  Frame %4d: A = %7.1f mm^2   gap min %.2f / med %.2f mm\n', ...
                fr, A_k, min(d), median(d));
        end

        safeName = matlab.lang.makeValidName(name);
        pngFile = fullfile(projectRoot, ...
            sprintf('contact_visualise_traj%02d_%s%s.png', t, safeName, suffix));
        exportgraphics(fig, pngFile, 'Resolution', 150);
        close(fig);
        fprintf('  Saved: %s\n', pngFile);
    end
end

%% =================== RUN CONTACT ACROSS ALL FRAMES ====================
fprintf('\n=== Per-frame contact computation (every %dth frame) ===\n', frameStep);

allAreas  = cell(nTraj, 1);
allFrames = cell(nTraj, 1);

totalFrames = 0;
for t = 1:nTraj
    if isExcludedTraj(t), continue; end
    nF = size(trajList(t).Transform.gTfi, 3);
    totalFrames = totalFrames + numel(1:frameStep:nF);
end
fprintf('Total frames to process: %d  (estimated %.1f - %.1f min)\n\n', ...
    totalFrames, totalFrames*0.15/60, totalFrames*0.4/60);

t0_overall = tic;
for t = 1:nTraj
    if isExcludedTraj(t)
        fprintf('Traj %2d / %d: %-25s  rep %d  -> SKIPPED (excluded)\n', ...
            t, nTraj, char(trajNames(t)), trajRepIdx(t));
        continue;
    end
    name = char(trajNames(t));
    gTfi = trajList(t).Transform.gTfi;
    gTti = trajList(t).Transform.gTti;
    nFrames = size(gTfi,3);
    frames = 1:frameStep:nFrames;
    nF = numel(frames);

    fprintf('Traj %2d / %d: %-25s  rep %d  %4d frames -> ', t, nTraj, name, trajRepIdx(t), nF);
    A = nan(nF,1);
    t0 = tic;
    for k = 1:nF
        T_top = gTfi(:,:,frames(k));
        T_bot = gTti(:,:,frames(k));
        if ~isValidTransform(T_top, opts) || ~isValidTransform(T_bot, opts)
            continue;
        end
        Vt = (T_top * V_top_h).'; Vt = Vt(:,1:3);
        Vb = (T_bot * V_bot_h).'; Vb = Vb(:,1:3);
        master = buildBodyStruct(F_top, Vt);
        slave  = buildBodyStruct(F_bot, Vb);
        try, res = contactFcn(master, slave, contactTol_mm);
        catch
            try, res = contactFcn(master, slave, struct('tol', contactTol_mm));
            catch, continue;
            end
        end
        A_k = pickField(res, {'contactArea','area','A_total','A','contact_area'});
        if ~isnan(A_k), A(k) = A_k; end
    end
    allAreas{t}  = A;
    allFrames{t} = frames(:);
    fprintf('mean %.1f  std %.2f mm^2  (%.1fs)\n', ...
        mean(A,'omitnan'), std(A,0,'omitnan'), toc(t0));
end
fprintf('\nAll trajectories done in %.1f minutes.\n', toc(t0_overall)/60);

%% =================== BUILD XLSX: ONE SHEET PER CONDITION ==============
fprintf('\n=== Writing XLSX (%s) ===\n', xlsxFile);

masterSummary = table();

for c = 1:numel(conditions)
    cond = conditions{c};
    idxAll = find(strcmp(trajNames, cond));
    if isempty(idxAll), continue; end

    % Determine the kept reps for this condition
    repIdxsAll = trajRepIdx(idxAll);                       % usually [1 2 3 4 5]
    keptMask   = ~ismember(repIdxsAll, runsToExclude);
    idx        = idxAll(keptMask);
    keptReps   = repIdxsAll(keptMask);                     % original rep numbers (e.g. [2 3 4 5])
    nRep       = numel(idx);
    if nRep == 0, continue; end

    nFmax = max(cellfun(@numel, allAreas(idx)));
    frameAxis = nan(nFmax,1);
    [~, longestRepLocal] = max(cellfun(@numel, allAreas(idx)));
    frameAxis(1:numel(allFrames{idx(longestRepLocal)})) = allFrames{idx(longestRepLocal)};

    A_matrix   = nan(nFmax, nRep);
    dev_matrix = nan(nFmax, nRep);

    repMeans  = nan(nRep,1);
    repStds   = nan(nRep,1);
    repRMS    = nan(nRep,1);
    repMaxAbs = nan(nRep,1);
    repNvalid = nan(nRep,1);

    for r = 1:nRep
        A = allAreas{idx(r)};
        n = numel(A);
        A_matrix(1:n, r) = A;
        m = mean(A, 'omitnan');
        d = A - m;
        dev_matrix(1:n, r) = d;
        repMeans(r)  = m;
        repStds(r)   = std(d, 0, 'omitnan');
        repRMS(r)    = sqrt(mean(d.^2, 'omitnan'));
        repMaxAbs(r) = max(abs(d), [], 'omitnan');
        repNvalid(r) = sum(~isnan(A));
    end

    A_mean_overall  = mean(repMeans, 'omitnan');
    pct_of_true     = 100 * A_mean_overall / analyticalArea_mm2;
    sigma_within    = mean(repStds, 'omitnan');
    sigma_between   = std(repMeans, 0, 'omitnan');
    pooled_dev      = dev_matrix(:);
    pooled_dev      = pooled_dev(~isnan(pooled_dev));
    RMSE_total      = sqrt(mean(pooled_dev.^2));
    sigma_total     = std(pooled_dev, 0);

    % Use original rep numbers in column headers so the sheet is unambiguous
    repHeaders_A   = arrayfun(@(r) sprintf('rep%d_A_mm2',   r), keptReps(:).', 'UniformOutput', false);
    repHeaders_dev = arrayfun(@(r) sprintf('rep%d_dev_mm2', r), keptReps(:).', 'UniformOutput', false);
    headers = [{'frame'}, repHeaders_A, repHeaders_dev];
    dataBlock = [frameAxis, A_matrix, dev_matrix];

    nDataRows = size(dataBlock,1);
    cellBody = num2cell(dataBlock);
    for i = 1:numel(cellBody)
        if isnumeric(cellBody{i}) && all(isnan(cellBody{i}))
            cellBody{i} = '';
        end
    end

    titleCell = cell(3, numel(headers));
    titleCell{1,1} = sprintf('Condition: %s', cond);
    titleCell{2,1} = sprintf('Analytical area = %.1f mm^2,  tol = %.3f mm,  %d reps kept (original reps %s)', ...
        analyticalArea_mm2, contactTol_mm, nRep, mat2str(keptReps));
    titleCell{3,1} = sprintf('Excluded reps: %s', mat2str(runsToExclude));

    sep1 = cell(1, numel(headers));

    repSummaryHdr = cell(1, numel(headers));
    repSummaryHdr{1} = 'PER-REP SUMMARY';

    perRepRows = {
        'run_mean_mm2',  num2cell(repMeans).';
        'sigma_dev_mm2', num2cell(repStds).';
        'RMS_dev_mm2',   num2cell(repRMS).';
        'max_abs_dev_mm2', num2cell(repMaxAbs).';
        'n_valid_frames',  num2cell(repNvalid).';
    };
    perRepBlock = cell(size(perRepRows,1), numel(headers));
    for i = 1:size(perRepRows,1)
        perRepBlock{i,1} = perRepRows{i,1};
        startCol = 2;
        perRepBlock(i, startCol:startCol+nRep-1) = perRepRows{i,2};
    end

    sep2 = cell(1, numel(headers));

    condSummaryHdr = cell(1, numel(headers));
    condSummaryHdr{1} = 'PER-CONDITION SUMMARY';

    condRows = {
        'overall_mean_A_mm2',     A_mean_overall;
        'pct_of_analytical',      pct_of_true;
        'sigma_within_mm2',       sigma_within;
        'sigma_between_mm2',      sigma_between;
        'sigma_total_pooled_mm2', sigma_total;
        'RMSE_total_mm2',         RMSE_total;
    };
    condBlock = cell(size(condRows,1), numel(headers));
    for i = 1:size(condRows,1)
        condBlock{i,1} = condRows{i,1};
        condBlock{i,2} = condRows{i,2};
    end

    sheetCell = [ titleCell; ...
                  headers; ...
                  cellBody; ...
                  sep1; ...
                  repSummaryHdr; ...
                  perRepBlock; ...
                  sep2; ...
                  condSummaryHdr; ...
                  condBlock ];

    sheetName = matlab.lang.makeValidName(cond);
    if numel(sheetName) > 31, sheetName = sheetName(1:31); end
    writecell(sheetCell, xlsxFile, 'Sheet', sheetName);

    fprintf('  Wrote sheet: %s   (%d frames x %d reps,  sigma_w=%.2f, sigma_b=%.2f, RMSE=%.2f)\n', ...
        sheetName, nDataRows, nRep, sigma_within, sigma_between, RMSE_total);

    masterSummary = [masterSummary; ...
        table(string(cond), nRep, A_mean_overall, analyticalArea_mm2, pct_of_true, ...
              sigma_within, sigma_between, sigma_total, RMSE_total, ...
              'VariableNames', {'condition','reps','mean_A_mm2','analytical_mm2', ...
              'pct_of_analytical','sigma_within_mm2','sigma_between_mm2', ...
              'sigma_total_mm2','RMSE_total_mm2'})]; %#ok<AGROW>
end

writetable(masterSummary, xlsxFile, 'Sheet', 'Summary');
fprintf('  Wrote sheet: Summary\n');

% Self-describing exclusion record
exclusionT = table( ...
    {'runs_excluded'; 'rationale'; 'date'}, ...
    {mat2str(runsToExclude); ...
     'Procedural exclusion: tracker / setup issue during the excluded session.'; ...
     datestr(now,'yyyy-mm-dd HH:MM:SS')}, ...
    'VariableNames', {'field','value'});
writetable(exclusionT, xlsxFile, 'Sheet', 'Exclusion');

% Console summary
fprintf('\n========================================================================\n');
fprintf(' PER-CONDITION SUMMARY  (rep %s excluded; deviation from run mean is the tracking error)\n', ...
    mat2str(runsToExclude));
fprintf(' Analytical true contact area = %.1f mm^2\n', analyticalArea_mm2);
fprintf('========================================================================\n');
disp(masterSummary);

%% =================== PLOTS ============================================
for c = 1:numel(conditions)
    cond = conditions{c};
    idxAll = find(strcmp(trajNames, cond));
    if isempty(idxAll), continue; end
    repIdxsAll = trajRepIdx(idxAll);
    keptMask   = ~ismember(repIdxsAll, runsToExclude);
    idx        = idxAll(keptMask);
    keptReps   = repIdxsAll(keptMask);
    if isempty(idx), continue; end

    fig = figure('Color','w','Position',[60 60 1100 500], ...
        'Name', sprintf('Tracking error - %s', cond), 'Visible','off');
    hold on; grid on;
    repSigmas = nan(numel(idx),1);
    for r = 1:numel(idx)
        A  = allAreas{idx(r)};
        fr = allFrames{idx(r)};
        err = A - mean(A,'omitnan');
        repSigmas(r) = std(err, 0, 'omitnan');
        plot(fr, err, '-', 'LineWidth',1.0, 'Color', repColors(keptReps(r),:), ...
            'DisplayName', sprintf('Rep %d (sigma %.2f)', keptReps(r), repSigmas(r)));
    end
    yline(0, 'k', 'LineWidth',0.8, 'HandleVisibility','off');
    xlabel('Frame'); ylabel('Contact area deviation from run mean (mm^2)');
    title(sprintf('%s   |   %d reps   |   sigma_{within} = %.2f mm^2   [rep %s excluded]', ...
        cond, numel(idx), mean(repSigmas,'omitnan'), mat2str(runsToExclude)), ...
        'Interpreter','none');
    legend('Location','eastoutside');
    pngFile = fullfile(projectRoot, ...
        sprintf('tracking_error_%s%s.png', matlab.lang.makeValidName(cond), suffix));
    exportgraphics(fig, pngFile, 'Resolution', 180);
    close(fig);
    fprintf('  Saved: %s\n', pngFile);
end

fig = figure('Color','w','Position',[60 60 900 500], ...
    'Name', 'Tracking error per condition', 'Visible','off');
condCat = categorical(masterSummary.condition, masterSummary.condition);
bar(condCat, [masterSummary.sigma_within_mm2, masterSummary.sigma_between_mm2, masterSummary.RMSE_total_mm2]);
grid on;
ylabel('Tracking error (mm^2)');
legend({'\sigma_{within}', '\sigma_{between}', 'RMSE_{total}'}, 'Location','best');
title(sprintf('Tracking error vs camera motion (tol = %.3f mm, analytical = %.0f mm^2)   [rep %s excluded]', ...
    contactTol_mm, analyticalArea_mm2, mat2str(runsToExclude)));
pngFile = fullfile(projectRoot, sprintf('tracking_error_per_condition%s.png', suffix));
exportgraphics(fig, pngFile, 'Resolution', 180);
close(fig);
fprintf('  Saved: %s\n', pngFile);

fprintf('\nDone. Open %s to see one sheet per condition.\n', xlsxFile);

%% =======================================================================
%% Helpers
%% =======================================================================
function tf = isValidTransform(T, opts)
tf = false;
if ~isequal(size(T), [4 4]), return; end
if any(~isfinite(T(:))), return; end
if any(abs(T(1:3,4)) > opts.transformMaxTrans), return; end
R = T(1:3,1:3);
if norm(R'*R - eye(3), 'fro') > opts.rotOrthogonalityTol, return; end
if abs(det(R) - 1) > opts.rotOrthogonalityTol, return; end
tf = true;
end

function v = pickField(s, candidates)
v = nan;
for i = 1:numel(candidates)
    if isfield(s, candidates{i})
        v = s.(candidates{i}); return;
    end
end
end