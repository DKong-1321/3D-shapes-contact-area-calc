% Tolerance_sweep_tracking_error.m
% -------------------------------------------------------------------------
% Sweep contact tolerance for the tracking-error dataset, reporting both
% UNTRIMMED and TRIMMED results in the same CSV.
%
% Trim rule:
%   Trim the sampled frames IMMEDIATELY ADJACENT to each tracking gap
%   (NaN block from isValidTransform rejecting the pose). The very first
%   and last samples of each trajectory are NOT trimmed.
%
%   Specifically: for every contiguous run of valid sampled frames that
%   is bordered by a gap, drop the first/last gapEdgeTrim samples of
%   that run touching the gap.
%
%   This follows OptiTrack Motive's documented "trim tails" procedure
%   around tracking gaps, supported by Aurand et al. (2017) and Windolf
%   et al. (2008) on edge-of-volume tracker accuracy degradation.
%
% Outputs:
%   Tolerance_sweep_tracking_error.csv
%   Tolerance_sweep_tracking_error.png
%   tracking_deviation_<condition>_tol<X.XX>.png
% -------------------------------------------------------------------------

clear; clc; close all;

%% =========================== USER SETTINGS ============================
primaryFile  = 'error.mat';
projectRoot  = project_root();

femurStlPath = 'Femur_Bottom_finalfinal.stl';
tibiaStlPath = 'Tibia_Top_finalfinal.stl';

contactFcn          = @computeContactArea_STS_hybrid;
analyticalArea_mm2  = 2880;

tol_values_mm = 0:0.1:2.0;       % 21 points
frameStep     = 20;              % per request
gapEdgeTrim   = 1;               % sampled frames trimmed on each side of every gap

plotDeviationAtTol  = true;
deviationPlotTol_mm = 1.4;

opts.transformMaxTrans   = 5e3;
opts.rotOrthogonalityTol = 0.05;

conditions = {'Static', 'forward_backwards', 'side_to_side', 'up_down'};
repColors  = lines(8);

csvFile = fullfile(projectRoot, 'Tolerance_sweep_tracking_error.csv');
pngFile = fullfile(projectRoot, 'Tolerance_sweep_tracking_error.png');

%% =============================== LOAD =================================
fprintf('\n=== Tolerance_sweep_tracking_error (gap-edge trim) ===\n');
fprintf('frameStep = %d, gapEdgeTrim = %d sampled frame(s) per gap side\n', ...
    frameStep, gapEdgeTrim);
S = load(primaryFile);

try
    addpath(genpath(fullfile(projectRoot, 'external', 'OpticalTracking', 'lib')));
    addpath(genpath(fullfile(projectRoot, 'external', 'OpticalTracking', 'external')));
catch
end

m_top = stlread(femurStlPath); F_top = m_top.ConnectivityList; V_top = m_top.Points;
m_bot = stlread(tibiaStlPath); F_bot = m_bot.ConnectivityList; V_bot = m_bot.Points;

trajList = S.kinematics.trajectories;
nTraj    = numel(trajList);
trajNames = strings(nTraj,1);
for t = 1:nTraj
    try, trajNames(t) = string(trajList(t).LoadingCondition); catch, end
end

V_top_h = [V_top, ones(size(V_top,1),1)].';
V_bot_h = [V_bot, ones(size(V_bot,1),1)].';

%% =================== PRE-TRANSFORM ALL FRAMES =========================
fprintf('\nPre-transforming frames for all trajectories...\n');

frameData = cell(nTraj, 1);
for t = 1:nTraj
    gTfi = trajList(t).Transform.gTfi;
    gTti = trajList(t).Transform.gTti;
    nFrames = size(gTfi, 3);
    frameIdx = 1:frameStep:nFrames;
    nF = numel(frameIdx);

    Vt_frames = cell(nF, 1);
    Vb_frames = cell(nF, 1);
    validMask = false(nF, 1);
    for k = 1:nF
        T_top = gTfi(:,:,frameIdx(k));
        T_bot = gTti(:,:,frameIdx(k));
        if ~isValidTransform(T_top, opts) || ~isValidTransform(T_bot, opts)
            continue;
        end
        Vt = (T_top * V_top_h).'; Vt_frames{k} = Vt(:,1:3);
        Vb = (T_bot * V_bot_h).'; Vb_frames{k} = Vb(:,1:3);
        validMask(k) = true;
    end

    frameData{t} = struct( ...
        'Vt_frames', {Vt_frames}, ...
        'Vb_frames', {Vb_frames}, ...
        'frameIdx',  frameIdx, ...
        'valid',     validMask);
end

%% =============================== SWEEP ================================
nTol  = numel(tol_values_mm);
nCond = numel(conditions);

meanA_untrimmed = nan(nCond, nTol);
stdA_untrimmed  = nan(nCond, nTol);
meanA_trimmed   = nan(nCond, nTol);
stdA_trimmed    = nan(nCond, nTol);
repMeans_untrim = cell(nCond, 1);
repMeans_trim   = cell(nCond, 1);

devTolIdx = [];
deviationAreas  = cell(nCond, 1);
deviationFrames = cell(nCond, 1);
deviationKept   = cell(nCond, 1);
if plotDeviationAtTol
    [~, devTolIdx] = min(abs(tol_values_mm - deviationPlotTol_mm));
end

% Pre-compute the "kept after trim" mask for each trajectory.
% This depends on the area values (NaN gaps) which depend on tol,
% so we build it inside the sweep below.

fprintf('\nSweeping %d tolerance values across %d conditions...\n', nTol, nCond);
t0_overall = tic;

for ti = 1:nTol
    tol = tol_values_mm(ti);
    fprintf('  tol = %.2f mm:\n', tol);

    for c = 1:nCond
        cond   = conditions{c};
        repIdx = find(strcmp(trajNames, cond));
        nReps  = numel(repIdx);

        if isempty(repMeans_untrim{c})
            repMeans_untrim{c} = nan(nReps, nTol);
            repMeans_trim{c}   = nan(nReps, nTol);
        end

        rep_means_untrim = nan(nReps, 1);
        rep_means_trim   = nan(nReps, 1);

        if ti == devTolIdx
            deviationAreas{c}  = cell(nReps, 1);
            deviationFrames{c} = cell(nReps, 1);
            deviationKept{c}   = cell(nReps, 1);
        end

        for r = 1:nReps
            fd = frameData{repIdx(r)};
            nF = numel(fd.Vt_frames);
            A_frames = nan(nF, 1);
            for k = 1:nF
                if ~fd.valid(k), continue; end
                master = buildBodyStruct(F_top, fd.Vt_frames{k});
                slave  = buildBodyStruct(F_bot, fd.Vb_frames{k});
                try, res = contactFcn(master, slave, tol);
                catch
                    try, res = contactFcn(master, slave, struct('tol', tol));
                    catch, continue;
                    end
                end
                A_k = pickField(res, {'contactArea','area','A_total','A','contact_area'});
                if ~isnan(A_k), A_frames(k) = A_k; end
            end

            % Untrimmed
            rep_means_untrim(r) = mean(A_frames, 'omitnan');

            % Trimmed: drop gapEdgeTrim samples on each side of every NaN gap
            keptMask = gapEdgeTrimMask(A_frames, gapEdgeTrim);
            A_kept = A_frames;
            A_kept(~keptMask) = NaN;
            rep_means_trim(r) = mean(A_kept, 'omitnan');

            if ti == devTolIdx
                deviationAreas{c}{r}  = A_frames;
                deviationFrames{c}{r} = fd.frameIdx(:);
                deviationKept{c}{r}   = keptMask;
            end
        end

        meanA_untrimmed(c, ti) = mean(rep_means_untrim, 'omitnan');
        stdA_untrimmed(c, ti)  = std(rep_means_untrim, 0, 'omitnan');
        meanA_trimmed(c, ti)   = mean(rep_means_trim,   'omitnan');
        stdA_trimmed(c, ti)    = std(rep_means_trim,    0, 'omitnan');
        repMeans_untrim{c}(:, ti) = rep_means_untrim;
        repMeans_trim{c}(:, ti)   = rep_means_trim;

        fprintf('    %-20s: untrim mean=%7.1f std=%6.2f | trim mean=%7.1f std=%6.2f\n', ...
            cond, meanA_untrimmed(c,ti), stdA_untrimmed(c,ti), ...
            meanA_trimmed(c,ti), stdA_trimmed(c,ti));
    end
end
fprintf('Total elapsed: %.1f min\n', toc(t0_overall)/60);

%% =================== BUILD CSV ========================================
tblRows = {};
for c = 1:nCond
    cond  = conditions{c};
    nReps = size(repMeans_untrim{c}, 1);
    for ti = 1:nTol
        tol = tol_values_mm(ti);

        mA_u   = meanA_untrimmed(c, ti);
        sA_u   = stdA_untrimmed(c, ti);
        pct_u  = 100 * mA_u / analyticalArea_mm2;
        diff_u = 100 * (mA_u - analyticalArea_mm2) / analyticalArea_mm2;

        mA_t   = meanA_trimmed(c, ti);
        sA_t   = stdA_trimmed(c, ti);
        pct_t  = 100 * mA_t / analyticalArea_mm2;
        diff_t = 100 * (mA_t - analyticalArea_mm2) / analyticalArea_mm2;

        repVals = repMeans_trim{c}(:, ti);
        repPad  = nan(5, 1);
        repPad(1:min(nReps,5)) = repVals(1:min(nReps,5));

        tblRows(end+1, :) = { ...
            string(cond), tol, ...
            repPad(1), repPad(2), repPad(3), repPad(4), repPad(5), ...
            mA_u, sA_u, pct_u, diff_u, ...
            mA_t, sA_t, pct_t, diff_t}; %#ok<AGROW>
    end
end
T = cell2table(tblRows, 'VariableNames', { ...
    'condition','tol_mm', ...
    'A_rep1_trim_mm2','A_rep2_trim_mm2','A_rep3_trim_mm2','A_rep4_trim_mm2','A_rep5_trim_mm2', ...
    'mean_A_untrim_mm2','std_A_untrim_mm2','pct_of_analytical_untrim','pct_diff_untrim', ...
    'mean_A_trim_mm2','std_A_trim_mm2','pct_of_analytical_trim','pct_diff_trim'});
writetable(T, csvFile);
fprintf('\nWrote: %s\n', csvFile);

%% =================== REPORT +/-15% RANGES =============================
fprintf('\n+/-15%% range (trimmed):\n');
for c = 1:nCond
    diff_pct_c = 100 * (meanA_trimmed(c,:) - analyticalArea_mm2) / analyticalArea_mm2;
    in_range = tol_values_mm(abs(diff_pct_c) <= 15);
    if isempty(in_range)
        fprintf('  %-20s: none in sweep range\n', conditions{c});
    else
        fprintf('  %-20s: %.2f - %.2f mm  (%d points)\n', ...
            conditions{c}, min(in_range), max(in_range), numel(in_range));
    end
end

fprintf('\n+/-15%% range (untrimmed):\n');
for c = 1:nCond
    diff_pct_c = 100 * (meanA_untrimmed(c,:) - analyticalArea_mm2) / analyticalArea_mm2;
    in_range = tol_values_mm(abs(diff_pct_c) <= 15);
    if isempty(in_range)
        fprintf('  %-20s: none in sweep range\n', conditions{c});
    else
        fprintf('  %-20s: %.2f - %.2f mm  (%d points)\n', ...
            conditions{c}, min(in_range), max(in_range), numel(in_range));
    end
end

%% =================== MAIN SWEEP PLOT (TRIMMED) ========================
fig = figure('Color','w','Position',[60 60 1100 650], 'Visible','off');
hold on; grid on;
colors = lines(nCond);
for c = 1:nCond
    plot(tol_values_mm, meanA_trimmed(c,:), '-o', 'LineWidth', 2, ...
        'Color', colors(c,:), 'MarkerFaceColor', colors(c,:), ...
        'MarkerSize', 5, 'DisplayName', conditions{c});
end
meanAcrossCond = mean(meanA_trimmed, 1, 'omitnan');
plot(tol_values_mm, meanAcrossCond, '-', 'LineWidth', 3, ...
    'Color', [0 0 0], 'DisplayName', sprintf('MEAN of %d conditions', nCond));

yline(analyticalArea_mm2, 'k-', 'LineWidth', 1.5, ...
    'DisplayName', sprintf('analytical = %.0f mm^2', analyticalArea_mm2));
yline(analyticalArea_mm2*1.15, 'k--', 'LineWidth', 1.0, 'HandleVisibility','off');
yline(analyticalArea_mm2*0.85, 'k--', 'LineWidth', 1.0, 'HandleVisibility','off');
xlabel('Contact tolerance (mm)');
ylabel('Mean contact area across 5 reps (mm^2)');
title(sprintf('Tracking error (gap-edge trim, %d sample per gap side): contact area vs tolerance', ...
    gapEdgeTrim));
legend('Location','best','Interpreter','none');
exportgraphics(fig, pngFile, 'Resolution', 200);
close(fig);
fprintf('Wrote: %s\n', pngFile);

%% =================== PER-CONDITION DEVIATION PLOTS ====================
if plotDeviationAtTol
    fprintf('\nGenerating deviation-from-run-mean plots at tol = %.2f mm...\n', ...
        tol_values_mm(devTolIdx));

    for c = 1:nCond
        cond = conditions{c};
        Areps = deviationAreas{c};
        Freps = deviationFrames{c};
        Kreps = deviationKept{c};
        if isempty(Areps), continue; end
        nReps = numel(Areps);

        fig = figure('Color','w','Position',[60 60 1100 500], ...
            'Name', sprintf('Tracking deviation - %s', cond), 'Visible','off');
        hold on; grid on;
        repSigmas = nan(nReps, 1);
        for r = 1:nReps
            A    = Areps{r};
            fr   = Freps{r};
            kept = Kreps{r};

            % Faint dotted: untrimmed full trace
            plot(fr, A - mean(A,'omitnan'), ':', 'LineWidth', 0.7, ...
                'Color', [repColors(r,:) 0.4], 'HandleVisibility','off');

            % Bold solid: trimmed
            A_kept = A; A_kept(~kept) = NaN;
            err = A_kept - mean(A_kept, 'omitnan');
            repSigmas(r) = std(err, 0, 'omitnan');
            plot(fr, err, '-', 'LineWidth', 1.4, 'Color', repColors(r,:), ...
                'DisplayName', sprintf('Rep %d (sigma_{trim} = %.2f)', r, repSigmas(r)));
        end
        yline(0, 'k', 'LineWidth', 0.8, 'HandleVisibility','off');
        xlabel('Frame');
        ylabel('Contact area deviation from rep mean (mm^2)');
        title(sprintf(['%s   |   tol = %.2f mm   |   gap-edge trim = %d sample per side   ' ...
                       '|   mean sigma_{within, trim} = %.2f'], ...
            cond, tol_values_mm(devTolIdx), gapEdgeTrim, ...
            mean(repSigmas,'omitnan')), 'Interpreter','none');
        legend('Location','eastoutside');
        outFile = fullfile(projectRoot, sprintf('tracking_deviation_%s_tol%.2f.png', ...
            matlab.lang.makeValidName(cond), tol_values_mm(devTolIdx)));
        exportgraphics(fig, outFile, 'Resolution', 180);
        close(fig);
        fprintf('  Saved: %s\n', outFile);
    end
end

fprintf('\nDone.\n');

%% =======================================================================
function keptMask = gapEdgeTrimMask(A, gapEdgeTrim)
% Build a logical mask of which sampled frames survive the gap-edge trim.
% For every contiguous run of non-NaN values in A:
%   - If the run is bordered by a NaN gap at its LEFT, drop the first
%     gapEdgeTrim samples of the run.
%   - If the run is bordered by a NaN gap at its RIGHT, drop the last
%     gapEdgeTrim samples of the run.
% The very start and very end of A are NOT considered gap edges, so the
% first/last samples of the trajectory are preserved unless they're part
% of a run that touches an internal NaN gap.

    n = numel(A);
    keptMask = ~isnan(A);            % start with all valid samples
    if gapEdgeTrim <= 0, return; end
    if ~any(keptMask), return; end

    % Find run boundaries
    d = diff([false; keptMask(:); false]);
    starts = find(d == 1);           % start indices of valid runs
    ends   = find(d == -1) - 1;      % end indices of valid runs

    for b = 1:numel(starts)
        s = starts(b);
        e = ends(b);

        leftEdgeIsGap  = (s > 1);    % anything before this run is NaN
        rightEdgeIsGap = (e < n);    % anything after this run is NaN

        runLen = e - s + 1;
        % How many to drop on left/right, capped at runLen
        nL = leftEdgeIsGap  * gapEdgeTrim;
        nR = rightEdgeIsGap * gapEdgeTrim;
        nL = min(nL, runLen);
        nR = min(nR, runLen - nL);   % don't double-count

        if nL > 0, keptMask(s : s+nL-1) = false; end
        if nR > 0, keptMask(e-nR+1 : e) = false; end
    end
end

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