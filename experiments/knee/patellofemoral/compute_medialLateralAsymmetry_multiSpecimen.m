% compute_medialLateralAsymmetry_multiSpecimen.m
% -------------------------------------------------------------------------
% Medial-lateral patellofemoral contact-patch asymmetry across MMO-09,
% MMO-10, MMO-11 at tol = 1.5 mm.
%
% SPLIT METHOD
%   Each STL is in its own anatomical frame: x-axis runs medial-lateral
%   with the origin at the midpoint between the medial and lateral
%   landmarks. Every triangle is permanently labelled "lateral" if its
%   STL-frame centroid has x > 0, "medial" if x < 0 (for a right knee;
%   flipped for left). Labels are pre-computed ONCE per bone.
%
% OPTIONAL VISUALISATION (set runVisualisation = true)
%   For each specimen, builds a 6 x 2 grid figure showing the split and
%   contact patch at 6 selected flexion angles (rows) x patella + femur
%   (columns). Colours:
%     blue   = medial triangles
%     orange = lateral triangles
%     red    = contact patch overlay
%     yellow = split plane (x=0 in bone frame, transformed to world)
% -------------------------------------------------------------------------

clear; clc; close all;

%% =========================== USER SETTINGS ============================
projectRoot = project_root();
if isempty(projectRoot), projectRoot = pwd; end

modelDir = fullfile(projectRoot, 'model');
outDir   = fullfile(projectRoot, 'out_PFcontact');
if ~exist(outDir,'dir'), mkdir(outDir); end
stamp = datestr(now,'yyyymmdd_HHMMSS');

tol             = 1.5;
maxFlexionDeg   = 120;
nSamples        = 20;
right_knee_arg  = false;
stylusTipOffset = [0 0 0];

% ----- Visualisation toggle -----
runVisualisation  = true;
% 6 angles to show in the grid (deg). Script picks the nearest sampled
% frame to each of these for visualisation.
vizAngles_deg     = [0, 24, 48, 72, 96, 120];
% Visual colours
vizMedColor       = [0.20 0.55 0.85];   % blue
vizLatColor       = [0.90 0.35 0.20];   % orange
vizContactColor   = [0.80 0.05 0.05];   % red
vizPlaneColor     = [1.00 0.95 0.30];   % yellow
vizPlaneAlpha     = 0.22;
vizBoneAlpha      = 0.70;

specimens = { ...
    struct( ...
        'name',          'MMO-09', ...
        'kinSubdirs',    {{ '9.MMO09', 'MMO-09_2025_01_23_154551' }}, ...
        'femurStl',      'MMO09_FemurModel_Coordinate.stl', ...
        'patellaStl',    'MMO09_PatellaModel.stl', ...
        'stem',          'MMO-09_2025_01_23_154551', ...
        'fid_femur_prox','128', 'fid_femur_med','129', 'fid_femur_lat','133', ...
        'fid_pat_med','131', 'fid_pat_lat','135', 'fid_pat_dist','137', 'fid_pat_prox','136', ...
        'fid_motion','144', 'minFrame',1, 'maxFrame',201, 'isRight', true), ...
    struct( ...
        'name',          'MMO-10', ...
        'kinSubdirs',    {{ '10.MMO10', 'MMO-10_2024_10_17_105748' }}, ...
        'femurStl',      'MMO10_FemurModel_Coordinate.stl', ...
        'patellaStl',    'MMO10_PatellaModel.stl', ...
        'stem',          'MMO-10_2024_10_17_105748', ...
        'fid_femur_prox','001', 'fid_femur_med','002', 'fid_femur_lat','003', ...
        'fid_pat_med','009', 'fid_pat_lat','007', 'fid_pat_dist','012', 'fid_pat_prox','011', ...
        'fid_motion','019', 'minFrame',250, 'maxFrame',801, 'isRight', true), ...
    struct( ...
        'name',          'MMO-11', ...
        'kinSubdirs',    {{ '11.MMO11', 'MMO-11_2024_10_29_104837' }}, ...
        'femurStl',      'MMO11-FemurModel.stl', ...
        'patellaStl',    'MMO11-PatellaModel.stl', ...
        'stem',          'MMO-11_2024_10_29_104837', ...
        'fid_femur_prox','001', 'fid_femur_med','002', 'fid_femur_lat','005', ...
        'fid_pat_med','004', 'fid_pat_lat','007', 'fid_pat_dist','008', 'fid_pat_prox','009', ...
        'fid_motion','015', 'minFrame',1, 'maxFrame',251, 'isRight', true) ...
};

% Bundle viz config to pass to the worker
vizCfg.run         = runVisualisation;
vizCfg.angles_deg  = vizAngles_deg;
vizCfg.medColor    = vizMedColor;
vizCfg.latColor    = vizLatColor;
vizCfg.contactColor= vizContactColor;
vizCfg.planeColor  = vizPlaneColor;
vizCfg.planeAlpha  = vizPlaneAlpha;
vizCfg.boneAlpha   = vizBoneAlpha;

%% ============================ LOOP ======================================
combinedRows  = {};
allFlexions   = cell(numel(specimens),1);
allAI_pat     = cell(numel(specimens),1);
allAI_fem     = cell(numel(specimens),1);
allAmed_pat   = cell(numel(specimens),1);
allAlat_pat   = cell(numel(specimens),1);
allAmed_fem   = cell(numel(specimens),1);
allAlat_fem   = cell(numel(specimens),1);
allNames      = cell(numel(specimens),1);

for sIdx = 1:numel(specimens)
    s = specimens{sIdx};
    fprintf('\n========================================================\n');
    fprintf(' Specimen %d / %d: %s   tol=%.2f mm   frames=[%d, %d]   nSamples=%d\n', ...
        sIdx, numel(specimens), s.name, tol, s.minFrame, s.maxFrame, nSamples);
    fprintf('========================================================\n');

    kinDir = '';
    kinCandidates = {};
    for kk = 1:numel(s.kinSubdirs)
        kinCandidates{end+1} = fullfile(projectRoot, 'data', s.kinSubdirs{kk}); %#ok<SAGROW>
    end
    kinCandidates{end+1} = fullfile(projectRoot, 'kinematics_data',    s.stem);
    kinCandidates{end+1} = fullfile(projectRoot, 'kinematics_data_v2', s.stem);
    kinCandidates{end+1} = fullfile(projectRoot, s.stem);
    for k = 1:numel(kinCandidates)
        if exist(kinCandidates{k},'dir')==7, kinDir = kinCandidates{k}; break; end
    end
    if isempty(kinDir)
        warning('Could not locate kinematics dir for %s.', s.name); continue;
    end

    femurStl   = fullfile(modelDir, s.femurStl);
    patellaStl = fullfile(modelDir, s.patellaStl);
    if exist(femurStl,'file')~=2 || exist(patellaStl,'file')~=2
        warning('STLs missing for %s.', s.name); continue;
    end

    try
        out = processSpecimen(s, kinDir, femurStl, patellaStl, ...
                              tol, maxFlexionDeg, nSamples, ...
                              right_knee_arg, s.isRight, stylusTipOffset, ...
                              outDir, stamp, vizCfg);
        combinedRows = [combinedRows; out.rows]; %#ok<AGROW>
        allFlexions{sIdx}   = out.flexionAngle;
        allAI_pat{sIdx}     = out.AI_pat;
        allAI_fem{sIdx}     = out.AI_fem;
        allAmed_pat{sIdx}   = out.A_med_pat;
        allAlat_pat{sIdx}   = out.A_lat_pat;
        allAmed_fem{sIdx}   = out.A_med_fem;
        allAlat_fem{sIdx}   = out.A_lat_fem;
        allNames{sIdx}      = s.name;
    catch ME
        warning('Specimen %s failed: %s', s.name, ME.message);
        fprintf(2, '%s\n', getReport(ME, 'extended', 'hyperlinks','off'));
    end
end

%% ============================ MEAN ROWS =================================
validIdx = find(~cellfun(@isempty, allAI_pat));
nValid   = numel(validIdx);

avgFlex = []; avgAI_pat = []; avgAI_fem = [];
if nValid >= 1
    avgFlex = allFlexions{validIdx(1)};
    nPts = numel(avgFlex);
    AIpat = nan(nPts, nValid); AIfem = nan(nPts, nValid);
    AmedP = nan(nPts, nValid); AlatP = nan(nPts, nValid);
    AmedF = nan(nPts, nValid); AlatF = nan(nPts, nValid);
    for j = 1:nValid
        sIdx = validIdx(j);
        f = allFlexions{sIdx};
        if numel(f) == nPts && all(abs(f - avgFlex) < 1e-6)
            AIpat(:,j) = allAI_pat{sIdx};   AIfem(:,j) = allAI_fem{sIdx};
            AmedP(:,j) = allAmed_pat{sIdx}; AlatP(:,j) = allAlat_pat{sIdx};
            AmedF(:,j) = allAmed_fem{sIdx}; AlatF(:,j) = allAlat_fem{sIdx};
        else
            AIpat(:,j) = interp1(f, allAI_pat{sIdx},   avgFlex, 'linear', NaN);
            AIfem(:,j) = interp1(f, allAI_fem{sIdx},   avgFlex, 'linear', NaN);
            AmedP(:,j) = interp1(f, allAmed_pat{sIdx}, avgFlex, 'linear', NaN);
            AlatP(:,j) = interp1(f, allAlat_pat{sIdx}, avgFlex, 'linear', NaN);
            AmedF(:,j) = interp1(f, allAmed_fem{sIdx}, avgFlex, 'linear', NaN);
            AlatF(:,j) = interp1(f, allAlat_fem{sIdx}, avgFlex, 'linear', NaN);
        end
    end
    avgAI_pat = mean(AIpat, 2, 'omitnan');
    avgAI_fem = mean(AIfem, 2, 'omitnan');

    for k = 1:nPts
        combinedRows(end+1, :) = { ...
            'MEAN', NaN, avgFlex(k), ...
            mean(AmedP(k,:),'omitnan'), mean(AlatP(k,:),'omitnan'), avgAI_pat(k), ...
            mean(AmedF(k,:),'omitnan'), mean(AlatF(k,:),'omitnan'), avgAI_fem(k)};  %#ok<AGROW>
    end
end

%% ============================ COMBINED CSV ==============================
if isempty(combinedRows)
    error('No specimens produced any data.');
end
T = cell2table(combinedRows, ...
    'VariableNames', {'specimen','frame','flexion_deg', ...
                      'patella_A_med_mm2','patella_A_lat_mm2','patella_AI', ...
                      'femur_A_med_mm2','femur_A_lat_mm2','femur_AI'});
combinedCsv = fullfile(outDir, ...
    sprintf('PFasymmetry_combined_tol%.2fmm_%s.csv', tol, stamp));
writetable(T, combinedCsv);
fprintf('\nCombined CSV written: %s\n', combinedCsv);

%% ============================ OVERLAY PLOT (2 PANELS) ===================
fig = figure('Color','w','Position',[80 60 1300 900]);
colors  = lines(numel(specimens));
markers = {'o','s','^'};

% --- Patella panel ---
subplot(2,1,1); hold on; grid on; box on;
for sIdx = 1:numel(specimens)
    if isempty(allAI_pat{sIdx}), continue; end
    plot(allFlexions{sIdx}, allAI_pat{sIdx}, ...
        '-', 'Marker', markers{min(sIdx, numel(markers))}, ...
        'LineWidth', 1.6, 'MarkerSize', 6, ...
        'Color', colors(sIdx,:), 'MarkerFaceColor', colors(sIdx,:), ...
        'DisplayName', allNames{sIdx});
end
if ~isempty(avgAI_pat)
    plot(avgFlex, avgAI_pat, '-o', 'LineWidth', 3.0, 'MarkerSize', 8, ...
        'Color', [0 0 0], 'MarkerFaceColor', [0 0 0], ...
        'DisplayName', sprintf('MEAN of %d specimens', nValid));
end
yline(0,'k:','LineWidth',0.8,'HandleVisibility','off');
ylim([-1 1]); xlim([0 maxFlexionDeg]);
xlabel('Knee flexion (deg)');
ylabel('Patella AI    (+ medial,  - lateral)');
title(sprintf('PATELLA medial-lateral asymmetry vs flexion   |   tol=%.2f mm', tol));
legend('Location','best','Interpreter','none');

% --- Femur panel ---
subplot(2,1,2); hold on; grid on; box on;
for sIdx = 1:numel(specimens)
    if isempty(allAI_fem{sIdx}), continue; end
    plot(allFlexions{sIdx}, allAI_fem{sIdx}, ...
        '-', 'Marker', markers{min(sIdx, numel(markers))}, ...
        'LineWidth', 1.6, 'MarkerSize', 6, ...
        'Color', colors(sIdx,:), 'MarkerFaceColor', colors(sIdx,:), ...
        'DisplayName', allNames{sIdx});
end
if ~isempty(avgAI_fem)
    plot(avgFlex, avgAI_fem, '-o', 'LineWidth', 3.0, 'MarkerSize', 8, ...
        'Color', [0 0 0], 'MarkerFaceColor', [0 0 0], ...
        'DisplayName', sprintf('MEAN of %d specimens', nValid));
end
yline(0,'k:','LineWidth',0.8,'HandleVisibility','off');
ylim([-1 1]); xlim([0 maxFlexionDeg]);
xlabel('Knee flexion (deg)');
ylabel('Femur AI    (+ medial,  - lateral)');
title(sprintf('FEMUR medial-lateral asymmetry vs flexion   |   tol=%.2f mm', tol));
legend('Location','best','Interpreter','none');

overlayPng = fullfile(outDir, sprintf('PFasymmetry_overlay_tol%.2fmm_%s.png', tol, stamp));
exportgraphics(fig, overlayPng, 'Resolution', 200);
fprintf('Overlay plot written: %s\n', overlayPng);

%% ============================ HEADLINE ==================================
fprintf('\n========================================================\n');
fprintf(' HEADLINE: medial-lateral asymmetry (per bone)\n');
fprintf(' (+ve = medial-biased, -ve = lateral-biased)\n\n');
for sIdx = 1:numel(specimens)
    if isempty(allAI_pat{sIdx}), continue; end
    fprintf('   %-8s  patella mean AI = %+.3f   femur mean AI = %+.3f\n', ...
        allNames{sIdx}, ...
        mean(allAI_pat{sIdx},'omitnan'), mean(allAI_fem{sIdx},'omitnan'));
end
if ~isempty(avgAI_pat)
    fprintf('\n   MEAN of %d:  patella = %+.3f   femur = %+.3f\n', ...
        nValid, mean(avgAI_pat,'omitnan'), mean(avgAI_fem,'omitnan'));
end
fprintf('========================================================\n');


%% =========================================================================
%% Per-specimen worker
%% =========================================================================
function out = processSpecimen(s, kinDir, femurStl, patellaStl, ...
                               tol, maxFlexionDeg, nSamples, ...
                               right_knee_arg, isRightKnee, stylusTipOffset, ...
                               outDir, stamp, vizCfg)

    [F_fem, V_fem] = loadStlMesh(femurStl,   'femur');
    [F_pat, V_pat] = loadStlMesh(patellaStl, 'patella');

    % ------------------ PRE-COMPUTE SIDE LABELS (ONCE) ------------------
    [sideLabels_fem, isLat_fem] = computeSideLabels(F_fem, V_fem, isRightKnee);
    [sideLabels_pat, isLat_pat] = computeSideLabels(F_pat, V_pat, isRightKnee);

    fprintf('  Femur:   %d triangles  ->  %d medial, %d lateral (%.1f%% lateral)\n', ...
        size(F_fem,1), nnz(strcmp(sideLabels_fem,'med')), nnz(isLat_fem), ...
        100*nnz(isLat_fem)/size(F_fem,1));
    fprintf('  Patella: %d triangles  ->  %d medial, %d lateral (%.1f%% lateral)\n', ...
        size(F_pat,1), nnz(strcmp(sideLabels_pat,'med')), nnz(isLat_pat), ...
        100*nnz(isLat_pat)/size(F_pat,1));

    faceAreas_fem = triFaceAreas(F_fem, V_fem);
    faceAreas_pat = triFaceAreas(F_pat, V_pat);

    % ------------------ DIGITISE LANDMARKS, BUILD FRAMES -----------------
    fL_med  = digitiseLandmark(kinDir, s.stem, s.fid_femur_med,  'Femur',   stylusTipOffset);
    fL_lat  = digitiseLandmark(kinDir, s.stem, s.fid_femur_lat,  'Femur',   stylusTipOffset);
    fL_prox = digitiseLandmark(kinDir, s.stem, s.fid_femur_prox, 'Femur',   stylusTipOffset);
    pL_med  = digitiseLandmark(kinDir, s.stem, s.fid_pat_med,    'Patella', stylusTipOffset);
    pL_lat  = digitiseLandmark(kinDir, s.stem, s.fid_pat_lat,    'Patella', stylusTipOffset);
    pL_dist = digitiseLandmark(kinDir, s.stem, s.fid_pat_dist,   'Patella', stylusTipOffset);
    pL_prox = digitiseLandmark(kinDir, s.stem, s.fid_pat_prox,   'Patella', stylusTipOffset);

    [trackerT_anat_fem, ~] = defineBodyFixedFrameFemur_v2( ...
        fL_med(:)', fL_lat(:)', fL_prox(:)', right_knee_arg);
    [trackerT_anat_pat, ~] = defineBodyFixedFramePatella_4points( ...
        pL_med(:)', pL_lat(:)', pL_dist(:)', pL_prox(:)', right_knee_arg);

    motionCsv = fullfile(kinDir, sprintf('%s_%s_6d.csv', s.stem, s.fid_motion));
    assert(exist(motionCsv,'file')==2, 'Motion CSV not found: %s', motionCsv);
    M = readRigidBodyPoses(motionCsv);
    nFrames = size(M.Femur.T, 3);

    fStart = max(1, s.minFrame);
    fEnd   = min(nFrames, s.maxFrame);
    assert(fEnd > fStart, '%s: maxFrame <= minFrame.', s.name);

    frameIdx = unique(round(linspace(fStart, fEnd, nSamples)));
    nA = numel(frameIdx);
    degPerFrame  = maxFlexionDeg / max(fEnd - fStart, 1);
    flexionAngle = (frameIdx(:) - fStart) * degPerFrame;
    fprintf('  sampling %d frames in [%d, %d]\n', nA, fStart, fEnd);

    A_med_pat = nan(nA,1); A_lat_pat = nan(nA,1); AI_pat = nan(nA,1);
    A_med_fem = nan(nA,1); A_lat_fem = nan(nA,1); AI_fem = nan(nA,1);

    % --- Decide which sample indices to use for visualisation -----------
    if vizCfg.run
        vizSampleIdx = nan(numel(vizCfg.angles_deg), 1);
        for vv = 1:numel(vizCfg.angles_deg)
            [~, vizSampleIdx(vv)] = min(abs(flexionAngle - vizCfg.angles_deg(vv)));
        end
        vizSampleIdx = unique(vizSampleIdx, 'stable');
        % Storage for visualisation snapshots
        vizStore = struct( ...
            'Vf', cell(numel(vizSampleIdx),1), ...
            'Vp', cell(numel(vizSampleIdx),1), ...
            'wT_anatFem', cell(numel(vizSampleIdx),1), ...
            'wT_anatPat', cell(numel(vizSampleIdx),1), ...
            'maskFem', cell(numel(vizSampleIdx),1), ...
            'maskPat', cell(numel(vizSampleIdx),1), ...
            'flex', cell(numel(vizSampleIdx),1), ...
            'AI_pat', cell(numel(vizSampleIdx),1), ...
            'AI_fem', cell(numel(vizSampleIdx),1));
    else
        vizSampleIdx = [];
        vizStore = struct([]);
    end

    tStart = tic;
    for k = 1:nA
        f = frameIdx(k);
        Tfem_track = M.Femur.T(:,:,f);
        Tpat_track = M.Patella.T(:,:,f);
        if any(~isfinite(Tfem_track(:))) || any(~isfinite(Tpat_track(:)))
            continue;
        end

        wT_anatFem = Tfem_track * trackerT_anat_fem;
        wT_anatPat = Tpat_track * trackerT_anat_pat;

        Vf_w = (wT_anatFem * [V_fem, ones(size(V_fem,1),1)].').'; Vf_w = Vf_w(:,1:3);
        Vp_w = (wT_anatPat * [V_pat, ones(size(V_pat,1),1)].').'; Vp_w = Vp_w(:,1:3);

        femBody = buildBodyStruct(F_fem, Vf_w);
        patBody = buildBodyStruct(F_pat, Vp_w);

        maskPat = false(size(F_pat,1),1);
        maskFem = false(size(F_fem,1),1);

        try
            resA = computeContactArea_STS_hybrid(femBody, patBody, tol);
            if numel(resA.contactMask) == size(F_pat,1)
                maskPat = logical(resA.contactMask(:));
            end
        catch ME
            warning('frame %d: femur->patella contact failed: %s', f, ME.message);
        end

        try
            resB = computeContactArea_STS_hybrid(patBody, femBody, tol);
            if numel(resB.contactMask) == size(F_fem,1)
                maskFem = logical(resB.contactMask(:));
            end
        catch ME
            warning('frame %d: patella->femur contact failed: %s', f, ME.message);
        end

        [A_med_pat(k), A_lat_pat(k), AI_pat(k)] = sideAreas( ...
            maskPat, sideLabels_pat, faceAreas_pat);
        [A_med_fem(k), A_lat_fem(k), AI_fem(k)] = sideAreas( ...
            maskFem, sideLabels_fem, faceAreas_fem);

        % Store viz snapshot if this is a chosen frame
        if vizCfg.run
            vRow = find(vizSampleIdx == k, 1);
            if ~isempty(vRow)
                vizStore(vRow).Vf         = Vf_w;
                vizStore(vRow).Vp         = Vp_w;
                vizStore(vRow).wT_anatFem = wT_anatFem;
                vizStore(vRow).wT_anatPat = wT_anatPat;
                vizStore(vRow).maskFem    = maskFem;
                vizStore(vRow).maskPat    = maskPat;
                vizStore(vRow).flex       = flexionAngle(k);
                vizStore(vRow).AI_pat     = AI_pat(k);
                vizStore(vRow).AI_fem     = AI_fem(k);
            end
        end

        fprintf(['    sample %2d/%2d  frame %4d  flex=%6.2f deg  ' ...
                 'pat AI=%+.3f (M=%5.1f L=%5.1f)  ' ...
                 'fem AI=%+.3f (M=%5.1f L=%5.1f)  (%.1fs)\n'], ...
            k, nA, f, flexionAngle(k), ...
            AI_pat(k), A_med_pat(k), A_lat_pat(k), ...
            AI_fem(k), A_med_fem(k), A_lat_fem(k), toc(tStart));
    end

    % --- VISUALISATION GRID -----------------------------------------------
    if vizCfg.run && ~isempty(vizStore)
        renderSplitGrid(s.name, tol, vizStore, ...
            F_fem, V_fem, isLat_fem, ...
            F_pat, V_pat, isLat_pat, ...
            vizCfg, outDir, stamp);
    end

    % Per-specimen CSV
    perSpecCsv = fullfile(outDir, ...
        sprintf('PFasymmetry_%s_tol%.2fmm_%s.csv', s.name, tol, stamp));
    writetable(table(frameIdx(:), flexionAngle, ...
                     A_med_pat, A_lat_pat, AI_pat, ...
                     A_med_fem, A_lat_fem, AI_fem, ...
                     'VariableNames', {'frame','flexion_deg', ...
                     'patella_A_med_mm2','patella_A_lat_mm2','patella_AI', ...
                     'femur_A_med_mm2','femur_A_lat_mm2','femur_AI'}), ...
               perSpecCsv);
    fprintf('  per-specimen CSV: %s\n', perSpecCsv);

    % Per-specimen plot (patella + femur on one axes)
    fig = figure('Color','w','Position',[100 100 900 500], 'Visible','off');
    hold on; grid on; box on;
    plot(flexionAngle, AI_pat, '-o', 'LineWidth', 1.8, 'MarkerSize', 6, ...
        'DisplayName', 'Patella AI');
    plot(flexionAngle, AI_fem, '-s', 'LineWidth', 1.8, 'MarkerSize', 6, ...
        'DisplayName', 'Femur AI');
    yline(0, 'k:', 'LineWidth', 0.8, 'HandleVisibility','off');
    ylim([-1 1]); xlim([0 maxFlexionDeg]);
    xlabel('Knee flexion (deg)');
    ylabel('Asymmetry index    (+ medial,  - lateral)');
    title(sprintf('%s   |   PF asymmetry vs flexion   |   tol=%.2f mm', s.name, tol));
    legend('Location','best');
    perPng = fullfile(outDir, ...
        sprintf('PFasymmetry_%s_tol%.2fmm_%s.png', s.name, tol, stamp));
    exportgraphics(fig, perPng, 'Resolution', 200);
    close(fig);
    fprintf('  per-specimen plot: %s\n', perPng);

    rows = cell(nA, 9);
    for k = 1:nA
        rows{k,1} = s.name;
        rows{k,2} = frameIdx(k);
        rows{k,3} = flexionAngle(k);
        rows{k,4} = A_med_pat(k);
        rows{k,5} = A_lat_pat(k);
        rows{k,6} = AI_pat(k);
        rows{k,7} = A_med_fem(k);
        rows{k,8} = A_lat_fem(k);
        rows{k,9} = AI_fem(k);
    end

    out.rows         = rows;
    out.flexionAngle = flexionAngle;
    out.A_med_pat    = A_med_pat;
    out.A_lat_pat    = A_lat_pat;
    out.AI_pat       = AI_pat;
    out.A_med_fem    = A_med_fem;
    out.A_lat_fem    = A_lat_fem;
    out.AI_fem       = AI_fem;
end


%% =========================================================================
%% Visualisation grid (N rows = flexion angles, 2 cols = patella, femur)
%% =========================================================================
function renderSplitGrid(specimenName, tol, vizStore, ...
                         F_fem, V_fem_stl, isLat_fem, ...
                         F_pat, V_pat_stl, isLat_pat, ...
                         vizCfg, outDir, stamp)

    nRows = numel(vizStore);
    fig = figure('Color','w','Position',[40 40 900 250*nRows], ...
        'Name', sprintf('Med-Lat split + contact - %s', specimenName), ...
        'NumberTitle','off', 'Visible','off');

    for r = 1:nRows
        z = vizStore(r);

        % --- PATELLA panel ---
        subplot(nRows, 2, (r-1)*2 + 1);
        hold on; axis equal; axis off;
        plotSplitWithContact(F_pat, z.Vp, isLat_pat, z.maskPat, ...
            vizCfg.medColor, vizCfg.latColor, vizCfg.contactColor, vizCfg.boneAlpha);
        plotSplitPlaneWorld(z.wT_anatPat, V_pat_stl, vizCfg.planeColor, vizCfg.planeAlpha);
        view(35, 20); camlight headlight; lighting gouraud;
        title(sprintf('Patella  |  %.0f deg  |  AI = %+.3f', z.flex, z.AI_pat), ...
            'FontSize', 10);

        % --- FEMUR panel ---
        subplot(nRows, 2, (r-1)*2 + 2);
        hold on; axis equal; axis off;
        plotSplitWithContact(F_fem, z.Vf, isLat_fem, z.maskFem, ...
            vizCfg.medColor, vizCfg.latColor, vizCfg.contactColor, vizCfg.boneAlpha);
        plotSplitPlaneWorld(z.wT_anatFem, V_fem_stl, vizCfg.planeColor, vizCfg.planeAlpha);
        view(180, 0); camlight headlight; lighting gouraud;
        title(sprintf('Femur (posterior)  |  %.0f deg  |  AI = %+.3f', z.flex, z.AI_fem), ...
            'FontSize', 10);
    end

    sgtitle(sprintf('%s   |   med-lat split + contact patch   |   tol = %.2f mm', ...
        specimenName, tol), 'FontSize', 13, 'FontWeight', 'bold');

    outPng = fullfile(outDir, sprintf('PFasymmetry_visualisation_%s_tol%.2fmm_%s.png', ...
        specimenName, tol, stamp));
    exportgraphics(fig, outPng, 'Resolution', 200, 'BackgroundColor', 'white');
    close(fig);
    fprintf('  visualisation: %s\n', outPng);
end

function plotSplitWithContact(F, V, isLateral, contactMask, medCol, latCol, ctcCol, alpha)
    % Medial faces
    patch('Faces', F(~isLateral,:), 'Vertices', V, ...
        'FaceColor', medCol, 'EdgeColor', 'none', ...
        'FaceAlpha', alpha, 'FaceLighting','gouraud', ...
        'AmbientStrength',0.5, 'DiffuseStrength',0.6, 'SpecularStrength',0.2);
    % Lateral faces
    patch('Faces', F(isLateral,:), 'Vertices', V, ...
        'FaceColor', latCol, 'EdgeColor', 'none', ...
        'FaceAlpha', alpha, 'FaceLighting','gouraud', ...
        'AmbientStrength',0.5, 'DiffuseStrength',0.6, 'SpecularStrength',0.2);
    % Contact patch overlay
    if any(contactMask)
        patch('Faces', F(contactMask,:), 'Vertices', V, ...
            'FaceColor', ctcCol, 'EdgeColor', 'none', ...
            'FaceAlpha', 1.0, 'FaceLighting','gouraud', ...
            'AmbientStrength',0.6, 'DiffuseStrength',0.5);
    end
end

function plotSplitPlaneWorld(wT_anat, V_stl, planeColor, planeAlpha)
    % Build a quad for the x = 0 plane in the bone's STL frame, then
    % transform it to world coords using wT_anat. The plane spans the
    % bone's full Y/Z extent.
    yLim = [min(V_stl(:,2)), max(V_stl(:,2))];
    zLim = [min(V_stl(:,3)), max(V_stl(:,3))];
    padY = 0.05 * diff(yLim); padZ = 0.05 * diff(zLim);
    yLim = yLim + [-padY, padY];
    zLim = zLim + [-padZ, padZ];

    % Quad corners in bone frame (x = 0)
    corners_stl = [ ...
        0, yLim(1), zLim(1); ...
        0, yLim(2), zLim(1); ...
        0, yLim(2), zLim(2); ...
        0, yLim(1), zLim(2) ];

    % Transform to world frame
    corners_h = [corners_stl, ones(4,1)];
    corners_w = (wT_anat * corners_h.').';
    corners_w = corners_w(:,1:3);

    patch('Faces', [1 2 3 4], 'Vertices', corners_w, ...
        'FaceColor', planeColor, 'EdgeColor', 'none', ...
        'FaceAlpha', planeAlpha);
end


%% =========================================================================
%% Side labelling using STL x-axis (centroid rule)
%% =========================================================================
function [labels, isLateral] = computeSideLabels(F, V, isRightKnee)
    centroids = (V(F(:,1),:) + V(F(:,2),:) + V(F(:,3),:)) / 3;
    if isRightKnee
        isLateral = centroids(:,1) > 0;
    else
        isLateral = centroids(:,1) < 0;
    end
    labels = repmat({'med'}, size(F,1), 1);
    labels(isLateral) = {'lat'};
end

function [A_med, A_lat, AI] = sideAreas(mask, sideLabels, faceAreas)
    if ~any(mask)
        A_med = 0; A_lat = 0; AI = NaN; return;
    end
    contactSide = sideLabels(mask);
    contactArea = faceAreas(mask);
    A_med = sum(contactArea(strcmp(contactSide, 'med')));
    A_lat = sum(contactArea(strcmp(contactSide, 'lat')));
    if (A_med + A_lat) > 0
        AI = (A_med - A_lat) / (A_med + A_lat);
    else
        AI = NaN;
    end
end

function A = triFaceAreas(F, V)
    p1 = V(F(:,1), :); p2 = V(F(:,2), :); p3 = V(F(:,3), :);
    A = 0.5 * vecnorm(cross(p2 - p1, p3 - p1, 2), 2, 2);
end


%% =========================================================================
%% Helpers (same as compute_contactArea_multiSpecimen.m)
%% =========================================================================
function L_tracker = digitiseLandmark(kinDir, stem, fid, boneName, tipOffset)
    fname = fullfile(kinDir, sprintf('%s_%s_6d.csv', stem, fid));
    assert(exist(fname,'file')==2, 'File not found: %s', fname);
    P = readRigidBodyPoses(fname);
    fns = fieldnames(P); stylusKey = '';
    for k = 1:numel(fns)
        nm = lower(fns{k});
        if contains(nm,'stylus') || contains(nm,'shmm') || ...
           contains(nm,'probe')  || contains(nm,'pointer')
            stylusKey = fns{k}; break;
        end
    end
    assert(~isempty(stylusKey), 'No stylus body found in %s.', fname);
    nF = size(P.(stylusKey).T, 3);
    L_acc = zeros(3,1); n = 0;
    for f = 1:nF
        Ts = P.(stylusKey).T(:,:,f);
        Tb = P.(boneName).T(:,:,f);
        if any(isnan(Ts(:))) || any(isnan(Tb(:))), continue; end
        tipW = Ts * [tipOffset(:);1];
        tipB = Tb \ tipW;
        L_acc = L_acc + tipB(1:3); n = n + 1;
    end
    L_tracker = L_acc/n;
end

function S = readRigidBodyPoses(csvFile)
    fid = fopen(csvFile,'r'); cleaner = onCleanup(@() fclose(fid));
    for k = 1:4, fgetl(fid); end
    headerLine = fgetl(fid);
    headers = strsplit(strtrim(headerLine), ',');
    raw = readmatrix(csvFile, 'NumHeaderLines', 5);
    bodies = struct();
    for c = 2:numel(headers)
        tok = headers{c};
        if endsWith(tok,' q0')
            name = strtrim(tok(1:end-3));
            Q   = raw(:, c:c+3); Pxyz= raw(:, c+4:c+6);
            nF = size(Q,1); T  = nan(4,4,nF);
            for f = 1:nF
                if any(isnan(Q(f,:))) || any(isnan(Pxyz(f,:))), continue; end
                R = quat2rotmScalarFirst(Q(f,:));
                Th = eye(4); Th(1:3,1:3) = R; Th(1:3,4) = Pxyz(f,:)';
                T(:,:,f) = Th;
            end
            bodies.(matlab.lang.makeValidName(name)).T = T;
            bodies.(matlab.lang.makeValidName(name)).originalName = name;
        end
    end
    fns = fieldnames(bodies); S = struct();
    for k = 1:numel(fns)
        orig = bodies.(fns{k}).originalName;
        if     strcmpi(orig,'Femur'),   S.Femur   = bodies.(fns{k});
        elseif strcmpi(orig,'Patella'), S.Patella = bodies.(fns{k});
        elseif strcmpi(orig,'Tibia'),   S.Tibia   = bodies.(fns{k});
        else,                           S.(fns{k}) = bodies.(fns{k});
        end
    end
end

function R = quat2rotmScalarFirst(q)
    q = q(:)'; q = q/norm(q);
    w=q(1); x=q(2); y=q(3); z=q(4);
    R = [1-2*(y^2+z^2),  2*(x*y-z*w),  2*(x*z+y*w);
         2*(x*y+z*w),    1-2*(x^2+z^2), 2*(y*z-x*w);
         2*(x*z-y*w),    2*(y*z+x*w),  1-2*(x^2+y^2)];
end