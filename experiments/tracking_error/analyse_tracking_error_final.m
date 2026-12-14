% analyse_tracking_error_final.m
% -------------------------------------------------------------------------
% Combined pipeline:
%   1. Per-trajectory contact visualisation (3 frames: start / mid / end)
%      saved as PNG per trajectory.
%   2. Per-trajectory contact-area computation across all frames.
%   3. Tracking-error metric = deviation of contact area from THAT run's
%      own mean. This isolates the tracking noise from any systematic
%      offset (e.g. tilt-induced area underestimate).
%   4. Per-condition grouping with within / between / total sigma + RMS.
%   5. XLSX output with one sheet per condition. Each condition sheet has:
%        - One column per rep showing per-frame deviation from mean
%        - Summary rows at the bottom: mean, sigma, RMS per rep
%        - Plus per-rep run mean and overall condition stats
%      Final 'Summary' sheet pools the per-condition stats.
%
% Setup (confirmed):
%   * 4 motion conditions: Static, forward_backwards, side_to_side, up_down
%   * 5 repetitions per condition -> 20 trajectories
%   * Analytical (true) contact area = 2880 mm^2
% -------------------------------------------------------------------------

clear; clc; close all;

%% =========================== USER SETTINGS ============================
primaryFile  = 'error.mat';
projectRoot  = project_root();

femurStlPath = 'Femur_Bottom_finalfinal.stl';
tibiaStlPath = 'Tibia_Top_finalfinal.stl';

contactFcn    = @computeContactArea_STS_hybrid_1;
contactTol_mm = 1.50;

% Analytical (true) contact area
analyticalArea_mm2 = 2880;

% Speed
frameStep   = 8;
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

xlsxFile = fullfile(projectRoot, 'optical_tracking_error.xlsx');
% Delete pre-existing xlsx so we don't append into stale sheets
if exist(xlsxFile,'file') == 2, delete(xlsxFile); end

%% =============================== LOAD =================================
fprintf('\n=== analyse_tracking_error_final ===\n');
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

%% =================== TRAJECTORY INVENTORY =============================
fprintf('\n=== TRAJECTORY INVENTORY ===\n');
for t = 1:nTraj
    fprintf('  [%2d] %-25s  %4d frames\n', t, char(trajNames(t)), ...
        size(trajList(t).Transform.gTfi, 3));
end

%% =================== PER-TRAJECTORY VISUALISATION =====================
if opts.runVisualisation
    fprintf('\n=== Per-trajectory visualisation ===\n');
    for t = 1:nTraj
        name = char(trajNames(t));
        gTfi = trajList(t).Transform.gTfi;
        gTti = trajList(t).Transform.gTti;
        nF = size(gTfi,3);
        if nF < 3, continue; end

        pickFrames = unique([1, round(nF/2), nF]);
        nPick = numel(pickFrames);

        fig = figure('Color','w','Position',[60 60 1500 500], ...
            'Name', sprintf('Traj %d: %s', t, name), 'Visible','off');
        sgtitle(sprintf('Trajectory %d: %s  (%d frames)', t, name, nF), ...
            'Interpreter','none');

        fprintf('Traj %2d (%s):\n', t, name);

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
            sprintf('contact_visualise_traj%02d_%s.png', t, safeName));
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
    nF = size(trajList(t).Transform.gTfi, 3);
    totalFrames = totalFrames + numel(1:frameStep:nF);
end
fprintf('Total frames to process: %d  (estimated %.1f - %.1f min)\n\n', ...
    totalFrames, totalFrames*0.15/60, totalFrames*0.4/60);

t0_overall = tic;
for t = 1:nTraj
    name = char(trajNames(t));
    gTfi = trajList(t).Transform.gTfi;
    gTti = trajList(t).Transform.gTti;
    nFrames = size(gTfi,3);
    frames = 1:frameStep:nFrames;
    nF = numel(frames);

    fprintf('Traj %2d / %d: %-25s  %4d frames -> ', t, nTraj, name, nF);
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
% Each condition sheet layout:
%
%   Row 1     : title block (condition name, analytical area, etc.)
%   Row 3     : column headers
%               frame | rep1_A | rep2_A | ... | rep1_dev | rep2_dev | ...
%   Rows 4..  : per-frame data (one row per frame index)
%   Blank
%   Per-rep summary block (run mean, std of dev, RMS of dev, max |dev|, n_valid)
%   Blank
%   Per-condition summary block (sigma_within, sigma_between, RMSE_total, mean_A, %_of_analytical)
%
% That way each sheet is self-contained: open it and you see the raw data,
% then the per-rep stats, then the overall stats for that camera motion.

fprintf('\n=== Writing XLSX (%s) ===\n', xlsxFile);

% Collect per-condition summary numbers for the master Summary sheet
masterSummary = table();

for c = 1:numel(conditions)
    cond = conditions{c};
    idx  = find(strcmp(trajNames, cond));
    nRep = numel(idx);
    if nRep == 0, continue; end

    % Pad each rep's frame list and area list to the same length (the longest rep)
    nFmax = max(cellfun(@numel, allAreas(idx)));
    frameAxis = nan(nFmax,1);

    % Use the longest rep's frame numbers as the reference axis
    [~, longestRepLocal] = max(cellfun(@numel, allAreas(idx)));
    frameAxis(1:numel(allFrames{idx(longestRepLocal)})) = allFrames{idx(longestRepLocal)};

    A_matrix   = nan(nFmax, nRep);   % per-frame area per rep (padded with NaN)
    dev_matrix = nan(nFmax, nRep);   % per-frame deviation from rep's own mean

    repMeans = nan(nRep,1);
    repStds  = nan(nRep,1);
    repRMS   = nan(nRep,1);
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

    % Per-condition aggregates
    A_mean_overall  = mean(repMeans, 'omitnan');
    pct_of_true     = 100 * A_mean_overall / analyticalArea_mm2;
    sigma_within    = mean(repStds, 'omitnan');           % avg of per-rep stds
    sigma_between   = std(repMeans, 0, 'omitnan');        % std across rep means
    pooled_dev      = dev_matrix(:);
    pooled_dev      = pooled_dev(~isnan(pooled_dev));
    RMSE_total      = sqrt(mean(pooled_dev.^2));
    sigma_total     = std(pooled_dev, 0);

    % Build the sheet table
    repHeaders_A   = arrayfun(@(r) sprintf('rep%d_A_mm2',   r), 1:nRep, 'UniformOutput', false);
    repHeaders_dev = arrayfun(@(r) sprintf('rep%d_dev_mm2', r), 1:nRep, 'UniformOutput', false);

    headers = [{'frame'}, repHeaders_A, repHeaders_dev];
    dataBlock = [frameAxis, A_matrix, dev_matrix];

    % Convert to cell so we can append summary rows (mixed text + numbers)
    nDataRows = size(dataBlock,1);
    cellBody = num2cell(dataBlock);

    % Replace NaN with empty for cleaner Excel
    for i = 1:numel(cellBody)
        if isnumeric(cellBody{i}) && all(isnan(cellBody{i}))
            cellBody{i} = '';
        end
    end

    % Top title rows
    titleCell = cell(2, numel(headers));
    titleCell{1,1} = sprintf('Condition: %s', cond);
    titleCell{2,1} = sprintf('Analytical area = %.1f mm^2,  tol = %.3f mm,  %d reps', ...
        analyticalArea_mm2, contactTol_mm, nRep);

    % Empty separator
    sep1 = cell(1, numel(headers));

    % Per-rep summary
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
        % Place under the rep_dev columns to match where the data is
        startCol = 2;                       % first rep_A column
        perRepBlock(i, startCol:startCol+nRep-1) = perRepRows{i,2};
    end

    % Empty separator
    sep2 = cell(1, numel(headers));

    % Per-condition summary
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

    % Stack the sheet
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
    if numel(sheetName) > 31, sheetName = sheetName(1:31); end  % Excel sheet name limit
    writecell(sheetCell, xlsxFile, 'Sheet', sheetName);

    fprintf('  Wrote sheet: %s   (%d frames x %d reps,  sigma_w=%.2f, sigma_b=%.2f, RMSE=%.2f)\n', ...
        sheetName, nDataRows, nRep, sigma_within, sigma_between, RMSE_total);

    % Add to master summary
    masterSummary = [masterSummary; ...
        table(string(cond), nRep, A_mean_overall, analyticalArea_mm2, pct_of_true, ...
              sigma_within, sigma_between, sigma_total, RMSE_total, ...
              'VariableNames', {'condition','reps','mean_A_mm2','analytical_mm2', ...
              'pct_of_analytical','sigma_within_mm2','sigma_between_mm2', ...
              'sigma_total_mm2','RMSE_total_mm2'})]; %#ok<AGROW>
end

% Write the master Summary sheet
writetable(masterSummary, xlsxFile, 'Sheet', 'Summary');
fprintf('  Wrote sheet: Summary\n');

% Console summary print
fprintf('\n========================================================================\n');
fprintf(' PER-CONDITION SUMMARY  (deviation from run mean is the tracking error)\n');
fprintf(' Analytical true contact area = %.1f mm^2\n', analyticalArea_mm2);
fprintf('========================================================================\n');
disp(masterSummary);

%% =================== PLOTS ============================================
% Per-condition overlay
for c = 1:numel(conditions)
    cond = conditions{c};
    idx  = find(strcmp(trajNames, cond));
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
        plot(fr, err, '-', 'LineWidth',1.0, 'Color', repColors(r,:), ...
            'DisplayName', sprintf('Rep %d (sigma %.2f)', r, repSigmas(r)));
    end
    yline(0, 'k', 'LineWidth',0.8, 'HandleVisibility','off');
    xlabel('Frame'); ylabel('Contact area deviation from run mean (mm^2)');
    title(sprintf('%s   |   %d reps   |   sigma_{within} = %.2f mm^2', ...
        cond, numel(idx), mean(repSigmas,'omitnan')), 'Interpreter','none');
    legend('Location','eastoutside');
    pngFile = fullfile(projectRoot, ...
        sprintf('tracking_error_%s.png', matlab.lang.makeValidName(cond)));
    exportgraphics(fig, pngFile, 'Resolution', 180);
    close(fig);
    fprintf('  Saved: %s\n', pngFile);
end

% Bar chart per condition
fig = figure('Color','w','Position',[60 60 900 500], ...
    'Name', 'Tracking error per condition', 'Visible','off');
condCat = categorical(masterSummary.condition, masterSummary.condition);
bar(condCat, [masterSummary.sigma_within_mm2, masterSummary.sigma_between_mm2, masterSummary.RMSE_total_mm2]);
grid on;
ylabel('Tracking error (mm^2)');
legend({'\sigma_{within}', '\sigma_{between}', 'RMSE_{total}'}, 'Location','best');
title(sprintf('Tracking error vs camera motion (tol = %.3f mm, analytical = %.0f mm^2)', ...
    contactTol_mm, analyticalArea_mm2));
pngFile = fullfile(projectRoot, 'tracking_error_per_condition.png');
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