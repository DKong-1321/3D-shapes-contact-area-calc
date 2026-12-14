% Tolerance_sweep_tracking_error.m
% -------------------------------------------------------------------------
% Sweep contact tolerance for the tracking-error dataset.
%
% Setup (from error.mat):
%   * 4 motion conditions: Static, forward_backwards, side_to_side, up_down
%   * 5 reps per condition -> 20 trajectories
%   * Each rep is the same recorded motion applied through a different
%     digitisation, so spread across reps bundles digitisation + algorithm.
%
%   ** rep1 of each condition is EXCLUDED from the averaging (see sweep). **
%
% For each tolerance value (0 -> 2.0 mm in 0.1 mm steps):
%   For each condition (4):
%     For each rep (reps 2..5):
%       Compute contact area on every Nth frame, take the mean of valid
%       frames as that rep's contact area at this tolerance.
%     Average the kept rep means -> condition's mean A at this tolerance.
%
% Report per condition:
%   - Mean area vs tolerance curve
%   - Tolerance range that gives mean A within +/-10% of analytical
%
% Outputs:
%   Tolerance_sweep_tracking_error.csv   (one row per (condition, tol))
%   Tolerance_sweep_tracking_error.png   (4 curves on one plot)
% -------------------------------------------------------------------------

clear; clc; close all;

%% =========================== USER SETTINGS ============================
primaryFile  = 'error.mat';
projectRoot  = project_root();

femurStlPath = 'Femur_Bottom_finalfinal.stl';
tibiaStlPath = 'Tibia_Top_finalfinal.stl';

contactFcn          = @computeContactArea_STS_hybrid_1;
analyticalArea_mm2  = 2880;

% Tolerance sweep
tol_values_mm = 0:0.2:2.0;     % 21 points

% Frame subsampling (per rep)
% NOTE: this is the dominant cost driver. With 21 tolerances x 20 trajectories
% the total work is large; frameStep = 32 keeps it tractable while still
% averaging over many poses per rep. Increase if it's still too slow.
frameStep = 8;

% Transform validity
opts.transformMaxTrans   = 5e3;
opts.rotOrthogonalityTol = 0.05;

conditions = {'Static', 'forward_backwards', 'side_to_side', 'up_down'};

csvFile = fullfile(projectRoot, 'Tolerance_sweep_tracking_error.csv');
pngFile = fullfile(projectRoot, 'Tolerance_sweep_tracking_error.png');

%% =============================== LOAD =================================
fprintf('\n=== Tolerance_sweep_tracking_error ===\n');
assert(exist(primaryFile,'file')==2, 'Cannot find %s', primaryFile);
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

% Map condition -> trajectory indices
trajNames = strings(nTraj,1);
for t = 1:nTraj
    try, trajNames(t) = string(trajList(t).LoadingCondition); catch, end
end

V_top_h = [V_top, ones(size(V_top,1),1)].';
V_bot_h = [V_bot, ones(size(V_bot,1),1)].';

%% =================== PRE-TRANSFORM ALL FRAMES =========================
% For each trajectory, pre-transform every Nth frame's STL vertices once,
% then reuse those vertex arrays for all tolerance evaluations.
fprintf('\nPre-transforming frames for all trajectories (frameStep = %d)...\n', frameStep);

frameData = cell(nTraj, 1);  % each entry: struct with Vt_frames, Vb_frames, frameIdx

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
    fprintf('  traj %2d (%-25s): %3d valid frames of %3d\n', ...
        t, char(trajNames(t)), sum(validMask), nF);
end

%% =============================== SWEEP ================================
nTol = numel(tol_values_mm);
nCond = numel(conditions);

% Results: meanA(condition, tol), stdA(condition, tol), plus per-rep means
meanA = nan(nCond, nTol);
stdA  = nan(nCond, nTol);
repMeansAll = cell(nCond, 1);  % each: nReps x nTol matrix

fprintf('\nSweeping %d tolerance values across %d conditions...\n', nTol, nCond);
fprintf('(rep1 of each condition is excluded from the averaging)\n');
t0_overall = tic;

for ti = 1:nTol
    tol = tol_values_mm(ti);
    fprintf('  tol = %.2f mm:\n', tol);

    for c = 1:nCond
        cond = conditions{c};
        repIdx = find(strcmp(trajNames, cond));
        nReps = numel(repIdx);

        % --- Exclude rep1: drop the first rep of each condition ---
        keepMask = true(nReps, 1);
        if nReps >= 1, keepMask(1) = false; end

        if isempty(repMeansAll{c})
            repMeansAll{c} = nan(nReps, nTol);  % full size; rep1 row stays NaN
        end

        % Per rep: average contact area across all valid frames.
        % rep_means is kept full-length (rep1 left as NaN) so the per-rep
        % CSV columns and the omitnan stats line up with rep numbers.
        rep_means = nan(nReps, 1);
        for r = 1:nReps
            if ~keepMask(r), continue; end   % skip rep1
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
            rep_means(r) = mean(A_frames, 'omitnan');
        end

        meanA(c, ti) = mean(rep_means, 'omitnan');
        stdA(c, ti)  = std(rep_means, 0, 'omitnan');
        repMeansAll{c}(:, ti) = rep_means;

        fprintf('    %-20s: mean = %7.1f  std = %6.2f mm^2  (reps used: %d)\n', ...
            cond, meanA(c,ti), stdA(c,ti), sum(keepMask));
    end
end
fprintf('Total elapsed: %.1f min\n', toc(t0_overall)/60);

%% =================== AGGREGATE & BUILD TABLE ==========================
% Long-format CSV: one row per (condition, tolerance)
% rep1 columns are left as NaN since rep1 is excluded.
tblRows = {};
for c = 1:nCond
    cond = conditions{c};
    nReps = size(repMeansAll{c}, 1);
    for ti = 1:nTol
        tol = tol_values_mm(ti);
        mA = meanA(c, ti);
        sA = stdA(c, ti);
        pct = 100 * mA / analyticalArea_mm2;
        diff_pct = 100 * (mA - analyticalArea_mm2) / analyticalArea_mm2;
        within_10 = abs(diff_pct) <= 10;

        % Build per-rep area columns (rep1 stays NaN)
        repVals = repMeansAll{c}(:, ti);
        repPad  = nan(5, 1);  % pad to 5 to keep CSV columns consistent
        repPad(1:min(nReps,5)) = repVals(1:min(nReps,5));

        tblRows(end+1, :) = { ...
            string(cond), tol, ...
            repPad(1), repPad(2), repPad(3), repPad(4), repPad(5), ...
            mA, sA, pct, diff_pct, abs(diff_pct), within_10}; %#ok<AGROW>
    end
end

T = cell2table(tblRows, 'VariableNames', { ...
    'condition','tol_mm', ...
    'A_rep1_mm2','A_rep2_mm2','A_rep3_mm2','A_rep4_mm2','A_rep5_mm2', ...
    'mean_A_mm2','std_A_mm2','pct_of_analytical','pct_diff_from_analytical', ...
    'abs_pct_diff','within_10pct'});

writetable(T, csvFile);
fprintf('\nWrote: %s\n', csvFile);

%% =================== FIND +/-10% RANGE per CONDITION ==================
fprintf('\nTolerance range giving mean A within +/-10%% of analytical (%.0f mm^2):\n', ...
    analyticalArea_mm2);
for c = 1:nCond
    diff_pct_c = 100 * (meanA(c,:) - analyticalArea_mm2) / analyticalArea_mm2;
    in_range = tol_values_mm(abs(diff_pct_c) <= 10);
    if isempty(in_range)
        fprintf('  %-20s: none in sweep range\n', conditions{c});
    else
        fprintf('  %-20s: %.2f - %.2f mm  (%d points)\n', ...
            conditions{c}, min(in_range), max(in_range), numel(in_range));
    end
end

% Also report tol = 0 percentage diff per condition
fprintf('\nAt tol = 0 mm:\n');
for c = 1:nCond
    diff_pct_c = 100 * (meanA(c,1) - analyticalArea_mm2) / analyticalArea_mm2;
    fprintf('  %-20s: mean A = %7.2f mm^2  (%.2f%% of analytical, diff = %+.2f%%)\n', ...
        conditions{c}, meanA(c,1), 100*meanA(c,1)/analyticalArea_mm2, diff_pct_c);
end

%% =================== PLOT =============================================
fig = figure('Color','w','Position',[60 60 1100 650], 'Visible','off');
hold on; grid on;

colors = lines(nCond);
for c = 1:nCond
    plot(tol_values_mm, meanA(c,:), '-o', 'LineWidth', 2, ...
        'Color', colors(c,:), 'MarkerFaceColor', colors(c,:), ...
        'MarkerSize', 5, 'DisplayName', conditions{c});
end

yline(analyticalArea_mm2, 'k-', 'LineWidth', 1.5, ...
    'DisplayName', sprintf('analytical = %.0f mm^2', analyticalArea_mm2));
yline(analyticalArea_mm2*1.1, 'k--', 'LineWidth', 1.0, ...
    'DisplayName', '+10%');
yline(analyticalArea_mm2*0.9, 'k--', 'LineWidth', 1.0, ...
    'DisplayName', '-10%');

xlabel('Contact tolerance (mm)');
ylabel('Mean contact area across reps 2-5 (mm^2)');
title('Tracking error: contact area vs tolerance, by motion condition (rep1 excluded)');
legend('Location','best','Interpreter','none');
exportgraphics(fig, pngFile, 'Resolution', 200);
close(fig);
fprintf('Wrote: %s\n', pngFile);

fprintf('\nDone.\n');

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