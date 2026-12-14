% montecarlo_trackingUncertainty_heatmap.m
% -------------------------------------------------------------------------
% Monte Carlo sensitivity analysis of patellofemoral contact area and
% contact LOCATION with respect to optical-tracking uncertainty.
%
% This version reuses the *working* file-path / loading logic from
% compute_contactArea_multiSpecimen.m (kinSubdirs, landmark digitisation,
% anatomical-frame construction, motion CSV reading) instead of the old
% placeholder file names (kinematics_MMO-09.mat etc.) which did not exist.
%
% What it does, per specimen (MMO-09, MMO-10, MMO-11):
%   1. Load STLs, digitise landmarks, build body-fixed anatomical frames
%      and read the per-frame tracker poses  ->  done ONCE.
%   2. Generate N (=100) Monte Carlo "kinematic trials". Each trial draws a
%      fixed 6-DOF Gaussian noise offset for the femur tracker AND for the
%      patella tracker, applied across every sampled frame of that trial
%      (this models a consistent registration / tracking offset per trial,
%      i.e. natural trial-to-trial variation).
%   3. For each trial x frame, compute contact area in BOTH directions
%      (femur->patella and patella->femur) and accumulate which faces are
%      in contact.
%
% Noise model (FIXED 1-sigma per DOF, independent Normal draws):
%   - Translation in mm, rotation in DEGREES (converted internally to rad).
%   - Defaults below are taken from digitisation_error.xlsx "Transforms":
%       pooled per-pose rotation deviation  ~ 1.73 deg  -> rx (flexion axis)
%       per-axis translation deviation      ~ 0.3-0.7 mm
%
% Outputs (in ./mc_out):
%   - mc_results_<stamp>.mat            : all trial curves + per-face stats
%   - mc_contactArea_<name>.png         : mean +/- 1 SD area band per specimen
%   - mc_contactArea_all.png            : all specimens overlaid
%   - mc_heatmap_patella_<name>.png     : per-face contact PROBABILITY (patella)
%   - mc_heatmap_femur_<name>.png       : per-face contact PROBABILITY (femur)
%   - mc_dof_sensitivity_<name>.png     : which DOF dominates area variance
% -------------------------------------------------------------------------

clear; clc; close all;

%% =========================== USER SETTINGS ============================
projectRoot = project_root();
if isempty(projectRoot), projectRoot = pwd; end

modelDir = fullfile(projectRoot, 'model');
outDir   = fullfile(projectRoot, 'mc_out');
if ~exist(outDir,'dir'), mkdir(outDir); end
stamp = datestr(now,'yyyymmdd_HHMMSS');

% --- contact algorithm settings ---
% Must accept (master, slave, tol [, opts]) and return a struct with
% fields .contactArea and .contactMask (mask over the SLAVE faces).
% computeContactArea_STS / _hybrid both follow this convention.
contactFcn      = @computeContactArea_STS_hybrid;
tol             = 1.5;          % mm proximity tolerance
maxFlexionDeg   = 120;
nSamples        = 20;           % evenly-spaced frames per specimen
right_knee      = false;
stylusTipOffset = [0 0 0];

% --- Monte Carlo settings ---
nTrials    = 100;
rngSeed    = 42;                % for reproducibility

% noiseModePerFrame = false -> one fixed offset per trial (per bone),
%                              held constant across all frames of the trial
%                              (consistent registration error = "trials").
% noiseModePerFrame = true  -> independent jitter every frame (tracker jitter).
noiseModePerFrame = false;

% Apply tracking noise to which bodies?
applyNoiseFemur   = true;
applyNoisePatella = true;

% --- Per-DOF noise (1 sigma). Translation mm, rotation degrees. ---
% Sourced from digitisation_error.xlsx (Transforms sheet).
sigma_tx_mm   = 0.35;
sigma_ty_mm   = 0.30;
sigma_tz_mm   = 0.55;
sigma_rx_deg  = 1.7;     % flexion axis - pooled per-pose rotation deviation
sigma_ry_deg  = 1.0;
sigma_rz_deg  = 1.0;
sigmas = [sigma_tx_mm sigma_ty_mm sigma_tz_mm sigma_rx_deg sigma_ry_deg sigma_rz_deg];

% --- run the per-DOF sensitivity sweep on specimen 1? ---
doDofSensitivity = true;

%% ---- Per-specimen config (copied from compute_contactArea_multiSpecimen) ----
% minFrame is the frame where flexion = 0 deg; maxFrame is 120 deg.
specimens = { ...
    struct( ...
        'name',          'MMO-09', ...
        'kinSubdirs',    {{ '9.MMO09', 'MMO-09_2025_01_23_154551' }}, ...
        'femurStl',      'MMO09_FemurModel_Coordinate.stl', ...
        'patellaStl',    'MMO09_PatellaModel.stl', ...
        'stem',          'MMO-09_2025_01_23_154551', ...
        'fid_femur_prox','128', 'fid_femur_med', '129', 'fid_femur_lat', '133', ...
        'fid_pat_med',   '131', 'fid_pat_lat',   '135', ...
        'fid_pat_dist',  '137', 'fid_pat_prox',  '136', ...
        'fid_motion',    '144', 'minFrame', 1, 'maxFrame', 201 ), ...
    struct( ...
        'name',          'MMO-10', ...
        'kinSubdirs',    {{ '10.MMO10', 'MMO-10_2024_10_17_105748' }}, ...
        'femurStl',      'MMO10_FemurModel_Coordinate.stl', ...
        'patellaStl',    'MMO10_PatellaModel.stl', ...
        'stem',          'MMO-10_2024_10_17_105748', ...
        'fid_femur_prox','001', 'fid_femur_med', '002', 'fid_femur_lat', '003', ...
        'fid_pat_med',   '009', 'fid_pat_lat',   '007', ...
        'fid_pat_dist',  '012', 'fid_pat_prox',  '011', ...
        'fid_motion',    '019', 'minFrame', 250, 'maxFrame', 801 ), ...
    struct( ...
        'name',          'MMO-11', ...
        'kinSubdirs',    {{ '11.MMO11', 'MMO-11_2024_10_29_104837' }}, ...
        'femurStl',      'MMO11-FemurModel.stl', ...
        'patellaStl',    'MMO11-PatellaModel.stl', ...
        'stem',          'MMO-11_2024_10_29_104837', ...
        'fid_femur_prox','001', 'fid_femur_med', '002', 'fid_femur_lat', '005', ...
        'fid_pat_med',   '004', 'fid_pat_lat',   '007', ...
        'fid_pat_dist',  '008', 'fid_pat_prox',  '009', ...
        'fid_motion',    '015', 'minFrame', 1, 'maxFrame', 251 ) ...
};

rng(rngSeed);

%% =========================== LOOP OVER SPECIMENS ======================
allResults = struct([]);
allFlex    = {};
allMean    = {};
allNames   = {};

for sIdx = 1:numel(specimens)
    s = specimens{sIdx};
    fprintf('\n========================================================\n');
    fprintf(' Specimen %d/%d: %s   tol=%.2f mm   nTrials=%d   nSamples=%d\n', ...
        sIdx, numel(specimens), s.name, tol, nTrials, nSamples);
    fprintf('========================================================\n');

    % --- resolve kinematics directory (same search order as multispecimen) ---
    kinDir = resolveKinDir(projectRoot, s);
    if isempty(kinDir)
        warning('Could not locate kinematics dir for %s. Skipping.', s.name);
        continue;
    end
    femurStl   = fullfile(modelDir, s.femurStl);
    patellaStl = fullfile(modelDir, s.patellaStl);
    if exist(femurStl,'file')~=2 || exist(patellaStl,'file')~=2
        warning('STL(s) missing for %s. Skipping.', s.name); continue;
    end
    fprintf('  kinDir  : %s\n  femur   : %s\n  patella : %s\n', ...
        kinDir, femurStl, patellaStl);

    try
        % --- prepare geometry / frames / poses ONCE ---
        prep = prepareSpecimen(s, kinDir, femurStl, patellaStl, ...
                               maxFlexionDeg, nSamples, right_knee, stylusTipOffset);

        % --- run the Monte Carlo ---
        out = simulateMC(prep, tol, sigmas, nTrials, true, contactFcn, ...
                         noiseModePerFrame, applyNoiseFemur, applyNoisePatella);
        out.name = s.name;

        % --- per-specimen area band figure ---
        plotAreaBand(out, nTrials, fullfile(outDir, ...
            sprintf('mc_contactArea_%s.png', s.name)));

        % --- per-face heat maps (patella + femur) ---
        if out.haveHeatmap
            plotHeatmap(out.F_pat, out.V_pat, out.patProb, ...
                sprintf('%s patella: contact probability (N=%d trials)', s.name, nTrials), ...
                fullfile(outDir, sprintf('mc_heatmap_patella_%s.png', s.name)));
            plotHeatmap(out.F_fem, out.V_fem, out.femProb, ...
                sprintf('%s femur: contact probability (N=%d trials)', s.name, nTrials), ...
                fullfile(outDir, sprintf('mc_heatmap_femur_%s.png', s.name)));
        else
            warning(['%s: contact function did not return a face mask, so ', ...
                'heat maps were skipped. Set contactFcn to one that returns ', ...
                'results.contactMask (e.g. @computeContactArea_STS).'], s.name);
        end

        % --- store ---
        if isempty(allResults), allResults = out; else, allResults(end+1) = out; end %#ok<SAGROW>
        allFlex{end+1}  = out.flex_deg;   %#ok<SAGROW>
        allMean{end+1}  = out.A_mean;     %#ok<SAGROW>
        allNames{end+1} = s.name;         %#ok<SAGROW>

        fprintf('  Done %s. Mean area %.1f mm^2  (mean per-frame SD %.1f mm^2)\n', ...
            s.name, mean(out.A_mean,'omitnan'), mean(out.A_std,'omitnan'));
    catch ME
        warning('Specimen %s failed: %s', s.name, ME.message);
        fprintf(2, '%s\n', getReport(ME, 'extended', 'hyperlinks','off'));
    end
end

if isempty(allResults)
    error('No specimens produced data. Check paths / config above.');
end

%% =========================== COMBINED AREA PLOT =======================
fig = figure('Color','w','Position',[60 60 950 580], 'Visible','off');
hold on; grid on; box on;
cmap = lines(numel(allResults));
for s = 1:numel(allResults)
    r = allResults(s);
    fill([r.flex_deg; flipud(r.flex_deg)], ...
         [r.A_mean - r.A_std; flipud(r.A_mean + r.A_std)], ...
         cmap(s,:), 'EdgeColor','none', 'FaceAlpha', 0.18, 'HandleVisibility','off');
    plot(r.flex_deg, r.A_mean, '-o', 'Color', cmap(s,:), 'LineWidth', 1.8, ...
         'MarkerFaceColor', cmap(s,:), 'MarkerSize', 5, 'DisplayName', r.name);
end
xlabel('Knee flexion (deg)'); ylabel('Contact area (mm^2)');
title(sprintf('Monte Carlo: contact area \\pm 1 SD across %d trials', nTrials));
xlim([0 maxFlexionDeg]); legend('Location','best','Interpreter','none');
exportgraphics(fig, fullfile(outDir, 'mc_contactArea_all.png'), 'Resolution', 200);
close(fig);

%% =========================== DOF SENSITIVITY ==========================
% Re-run the MC on specimen 1 with each DOF's noise zeroed in turn and see
% how much the per-frame SD drops -> % contribution of each DOF.
if doDofSensitivity
    fprintf('\n=== DOF sensitivity (specimen %s) ===\n', allResults(1).name);
    % rebuild prep for the first valid specimen
    s1 = specimens{ find(strcmp(cellfun(@(c)c.name,specimens,'uni',0), ...
                              allResults(1).name),1) };
    kinDir1 = resolveKinDir(projectRoot, s1);
    prep1 = prepareSpecimen(s1, kinDir1, ...
        fullfile(modelDir,s1.femurStl), fullfile(modelDir,s1.patellaStl), ...
        maxFlexionDeg, nSamples, right_knee, stylusTipOffset);

    dofNames   = {'tx','ty','tz','rx','ry','rz'};
    nTrialsDof = max(20, round(nTrials/2));
    stdReduction = nan(6,1);
    for d = 1:6
        sigmaTest = sigmas; sigmaTest(d) = 0;
        od = simulateMC(prep1, tol, sigmaTest, nTrialsDof, false, contactFcn, ...
                        noiseModePerFrame, applyNoiseFemur, applyNoisePatella);
        stdReduction(d) = mean(od.A_std, 'omitnan');
        fprintf('  without %s noise: mean SD = %.2f mm^2\n', dofNames{d}, stdReduction(d));
    end
    baselineStd = mean(allResults(1).A_std, 'omitnan');
    pctContribution = 100 * (baselineStd - stdReduction) / baselineStd;

    fig = figure('Color','w','Position',[60 60 900 500], 'Visible','off');
    bar(categorical(dofNames, dofNames), pctContribution, ...
        'FaceColor',[0.3 0.5 0.8], 'EdgeColor','k');
    grid on; box on; ylabel('% of total contact-area variance');
    title(sprintf('DOF sensitivity: dominant tracking noise (%s)', allResults(1).name));
    exportgraphics(fig, fullfile(outDir, ...
        sprintf('mc_dof_sensitivity_%s.png', allResults(1).name)), 'Resolution', 200);
    close(fig);
end

%% =========================== SAVE EVERYTHING ==========================
save(fullfile(outDir, sprintf('mc_results_%s.mat', stamp)), ...
     'allResults', 'nTrials', 'tol', 'sigmas', 'sigma_tx_mm','sigma_ty_mm', ...
     'sigma_tz_mm','sigma_rx_deg','sigma_ry_deg','sigma_rz_deg', ...
     'noiseModePerFrame','specimens','-v7.3');
fprintf('\nAll done. Results in: %s\n', outDir);


%% =========================================================================
%% ============================ LOCAL FUNCTIONS ============================
%% =========================================================================

function kinDir = resolveKinDir(projectRoot, s)
% Same candidate search order as compute_contactArea_multiSpecimen.m
    kinDir = '';
    c = {};
    for kk = 1:numel(s.kinSubdirs)
        c{end+1} = fullfile(projectRoot, 'data', s.kinSubdirs{kk}); %#ok<AGROW>
    end
    c{end+1} = fullfile(projectRoot, 'kinematics_data',    s.stem);
    c{end+1} = fullfile(projectRoot, 'kinematics_data_v2', s.stem);
    c{end+1} = fullfile(projectRoot, s.stem);
    for k = 1:numel(c)
        if exist(c{k},'dir')==7, kinDir = c{k}; return; end
    end
end

% -------------------------------------------------------------------------
function prep = prepareSpecimen(s, kinDir, femurStl, patellaStl, ...
                                maxFlexionDeg, nSamples, right_knee, stylusTipOffset)
% Load meshes, build anatomical frames, read tracker poses, choose the
% sampled frames. Everything here is independent of the MC noise so it is
% computed once per specimen.

    [F_fem, V_fem] = loadStlMesh(femurStl,   'femur');
    [F_pat, V_pat] = loadStlMesh(patellaStl, 'patella');

    % --- landmark digitisation -> body-fixed anatomical frames ---
    fL_med  = digitiseLandmark(kinDir, s.stem, s.fid_femur_med,  'Femur',   stylusTipOffset);
    fL_lat  = digitiseLandmark(kinDir, s.stem, s.fid_femur_lat,  'Femur',   stylusTipOffset);
    fL_prox = digitiseLandmark(kinDir, s.stem, s.fid_femur_prox, 'Femur',   stylusTipOffset);
    pL_med  = digitiseLandmark(kinDir, s.stem, s.fid_pat_med,    'Patella', stylusTipOffset);
    pL_lat  = digitiseLandmark(kinDir, s.stem, s.fid_pat_lat,    'Patella', stylusTipOffset);
    pL_dist = digitiseLandmark(kinDir, s.stem, s.fid_pat_dist,   'Patella', stylusTipOffset);
    pL_prox = digitiseLandmark(kinDir, s.stem, s.fid_pat_prox,   'Patella', stylusTipOffset);

    [trackerT_anat_fem, ~] = defineBodyFixedFrameFemur_v2( ...
        fL_med(:)', fL_lat(:)', fL_prox(:)', right_knee);
    [trackerT_anat_pat, ~] = defineBodyFixedFramePatella_4points( ...
        pL_med(:)', pL_lat(:)', pL_dist(:)', pL_prox(:)', right_knee);

    % --- motion ---
    motionCsv = fullfile(kinDir, sprintf('%s_%s_6d.csv', s.stem, s.fid_motion));
    assert(exist(motionCsv,'file')==2, 'Motion CSV not found: %s', motionCsv);
    M = readRigidBodyPoses(motionCsv);
    nFrames = size(M.Femur.T, 3);

    fStart = max(1, s.minFrame);
    fEnd   = min(nFrames, s.maxFrame);
    assert(fEnd > fStart, '%s: maxFrame <= minFrame (or beyond trial length).', s.name);

    frameIdx     = unique(round(linspace(fStart, fEnd, nSamples)));
    nA           = numel(frameIdx);
    degPerFrame  = maxFlexionDeg / max(fEnd - fStart, 1);
    flex_deg     = (frameIdx(:) - fStart) * degPerFrame;

    % --- static body structs (masters), built once in anatomical frame ---
    femBody = buildBodyStruct(F_fem, V_fem);
    femBody.faceNormals = faceNormalsFromFV(F_fem, V_fem);
    femBody.bbox        = [min(V_fem); max(V_fem)]';
    patBody = buildBodyStruct(F_pat, V_pat);
    patBody.faceNormals = faceNormalsFromFV(F_pat, V_pat);
    patBody.bbox        = [min(V_pat); max(V_pat)]';

    % --- base geometry kept for transforming the slaves each frame ---
    prep.s          = s;
    prep.F_pat      = F_pat;   prep.V_pat = V_pat;
    prep.F_fem      = F_fem;   prep.V_fem = V_fem;
    prep.femBody    = femBody; prep.patBody = patBody;
    prep.cPat0      = patBody.centroids; prep.areaPat0 = patBody.areas; prep.NormPat0 = patBody.faceNormals;
    prep.cFem0      = femBody.centroids; prep.areaFem0 = femBody.areas; prep.NormFem0 = femBody.faceNormals;
    prep.trackerT_anat_fem = trackerT_anat_fem;
    prep.trackerT_anat_pat = trackerT_anat_pat;
    prep.flex_deg   = flex_deg;
    prep.frameIdx   = frameIdx;
    prep.nA         = nA;

    % store the per-sampled-frame tracker poses (NaN frames pre-screened)
    prep.Tfem = nan(4,4,nA);
    prep.Tpat = nan(4,4,nA);
    for k = 1:nA
        f  = frameIdx(k);
        Tf = M.Femur.T(:,:,f);
        Tp = M.Patella.T(:,:,f);
        if all(isfinite(Tf(:))) && all(isfinite(Tp(:)))
            prep.Tfem(:,:,k) = Tf;
            prep.Tpat(:,:,k) = Tp;
        end
    end
end

% -------------------------------------------------------------------------
function out = simulateMC(prep, tol, sigmas, nTrials, doHeatmap, contactFcn, ...
                          perFrame, applyFem, applyPat)
% Core Monte Carlo loop. Returns per-frame area stats and (optionally)
% per-face contact probability for patella and femur.

    nA   = prep.nA;
    F_pat = prep.F_pat; V_pat0 = prep.V_pat; cPat0 = prep.cPat0;
    areaPat0 = prep.areaPat0; NormPat0 = prep.NormPat0;
    F_fem = prep.F_fem; V_fem0 = prep.V_fem; cFem0 = prep.cFem0;
    areaFem0 = prep.areaFem0; NormFem0 = prep.NormFem0;
    femBody = prep.femBody; patBody = prep.patBody;

    A_trials = nan(nA, nTrials);

    % heat-map accumulators (per-face hit counts + valid-observation counts)
    patHit = zeros(size(F_pat,1),1); femHit = zeros(size(F_fem,1),1);
    nObsPat = 0; nObsFem = 0;
    haveHeatmap = doHeatmap;     % may be cleared if no mask returned

    optMask = struct('returnMask', true);

    tStart = tic;
    for t = 1:nTrials
        % one fixed offset per bone for the whole trial (unless per-frame)
        if ~perFrame
            if applyFem, dTf = sampleNoiseTransform(sigmas); else, dTf = eye(4); end
            if applyPat, dTp = sampleNoiseTransform(sigmas); else, dTp = eye(4); end
        end

        for k = 1:nA
            Tfem_track = prep.Tfem(:,:,k);
            Tpat_track = prep.Tpat(:,:,k);
            if any(~isfinite(Tfem_track(:))) || any(~isfinite(Tpat_track(:)))
                continue;
            end

            if perFrame
                if applyFem, dTf = sampleNoiseTransform(sigmas); else, dTf = eye(4); end
                if applyPat, dTp = sampleNoiseTransform(sigmas); else, dTp = eye(4); end
            end

            % noisy tracker poses -> anatomical poses
            wT_anatFem = (Tfem_track * dTf) * prep.trackerT_anat_fem;
            wT_anatPat = (Tpat_track * dTp) * prep.trackerT_anat_pat;

            % patella expressed in femur anatomical frame
            femT_pat = wT_anatFem \ wT_anatPat;
            R_fp = femT_pat(1:3,1:3); t_fp = femT_pat(1:3,4)';
            Vp_in_fem   = V_pat0   * R_fp' + t_fp;
            cPat_in_fem = cPat0    * R_fp' + t_fp;
            Npat_in_fem = NormPat0 * R_fp';

            % femur expressed in patella anatomical frame
            patT_fem = wT_anatPat \ wT_anatFem;
            R_pf = patT_fem(1:3,1:3); t_pf = patT_fem(1:3,4)';
            Vf_in_pat   = V_fem0   * R_pf' + t_pf;
            cFem_in_pat = cFem0    * R_pf' + t_pf;
            Nfem_in_pat = NormFem0 * R_pf';

            slaveA = struct('F',F_pat, 'V',Vp_in_fem, 'centroids',cPat_in_fem, ...
                            'areas',areaPat0, 'faceNormals',Npat_in_fem, ...
                            'bbox',[min(Vp_in_fem); max(Vp_in_fem)]');
            slaveB = struct('F',F_fem, 'V',Vf_in_pat, 'centroids',cFem_in_pat, ...
                            'areas',areaFem0, 'faceNormals',Nfem_in_pat, ...
                            'bbox',[min(Vf_in_pat); max(Vf_in_pat)]');

            try
                resA = callContact(contactFcn, femBody, slaveA, tol, optMask);   % mask over patella
                resB = callContact(contactFcn, patBody, slaveB, tol, optMask);   % mask over femur
                A_trials(k, t) = 0.5 * (resA.contactArea + resB.contactArea);

                if doHeatmap
                    mA = getMask(resA, size(F_pat,1));
                    mB = getMask(resB, size(F_fem,1));
                    if ~isempty(mA), patHit = patHit + mA; nObsPat = nObsPat + 1;
                    else, haveHeatmap = false; end
                    if ~isempty(mB), femHit = femHit + mB; nObsFem = nObsFem + 1;
                    else, haveHeatmap = false; end
                end
            catch
                A_trials(k, t) = NaN;
            end
        end

        if mod(t,10)==0 || t==1
            fprintf('    trial %3d/%d  (%.1f s)\n', t, nTrials, toc(tStart));
        end
    end

    out.flex_deg = prep.flex_deg;
    out.A_trials = A_trials;
    out.A_mean   = mean(A_trials, 2, 'omitnan');
    out.A_std    = std(A_trials, 0, 2, 'omitnan');
    out.A_p05    = prctile(A_trials, 5, 2);
    out.A_p95    = prctile(A_trials, 95, 2);

    out.F_pat = F_pat; out.V_pat = V_pat0;
    out.F_fem = F_fem; out.V_fem = V_fem0;
    out.haveHeatmap = haveHeatmap && nObsPat>0 && nObsFem>0;
    if out.haveHeatmap
        out.patProb = patHit / max(nObsPat,1);   % per-face contact probability
        out.femProb = femHit / max(nObsFem,1);
    else
        out.patProb = zeros(size(F_pat,1),1);
        out.femProb = zeros(size(F_fem,1),1);
    end
    out.patHit = patHit; out.femHit = femHit;
    out.nObsPat = nObsPat; out.nObsFem = nObsFem;
end

% -------------------------------------------------------------------------
function res = callContact(fcn, master, slave, tol, optMask)
% Call the contact function asking for the face mask. Falls back to the
% 3-argument form if the function does not accept an opts struct.
    try
        res = fcn(master, slave, tol, optMask);
    catch
        res = fcn(master, slave, tol);
    end
    if ~isstruct(res)
        % some implementations return [A, mask]
        A = res; res = struct('contactArea', A, 'contactMask', []);
    end
    if ~isfield(res,'contactArea'), res.contactArea = NaN; end
    if ~isfield(res,'contactMask'), res.contactMask = []; end
end

function m = getMask(res, nFaces)
% Return a numeric (0/1) column vector of length nFaces, or [] if absent.
    cm = res.contactMask;
    if isempty(cm), m = []; return; end
    cm = logical(cm(:));
    if numel(cm) ~= nFaces, m = []; return; end
    m = double(cm);
end

% -------------------------------------------------------------------------
function dT = sampleNoiseTransform(sig)
% 4x4 noise transform: small translation (mm) + small rotation about body
% axes. sig = [sx sy sz srx sry srz]; translations mm, rotations DEGREES.
    tx = sig(1)*randn(); ty = sig(2)*randn(); tz = sig(3)*randn();
    rx = deg2rad(sig(4)*randn());
    ry = deg2rad(sig(5)*randn());
    rz = deg2rad(sig(6)*randn());
    Rx = [1 0 0; 0 cos(rx) -sin(rx); 0 sin(rx) cos(rx)];
    Ry = [cos(ry) 0 sin(ry); 0 1 0; -sin(ry) 0 cos(ry)];
    Rz = [cos(rz) -sin(rz) 0; sin(rz) cos(rz) 0; 0 0 1];
    dT = eye(4);
    dT(1:3,1:3) = Rz*Ry*Rx;
    dT(1:3,4)   = [tx; ty; tz];
end

% -------------------------------------------------------------------------
function plotAreaBand(out, nTrials, outPng)
    fig = figure('Color','w','Position',[60 60 900 550], 'Visible','off');
    hold on; grid on; box on;
    fill([out.flex_deg; flipud(out.flex_deg)], ...
         [out.A_mean - out.A_std; flipud(out.A_mean + out.A_std)], ...
         [0.85 0.85 1.0], 'EdgeColor','none', 'DisplayName','mean \pm 1 SD');
    plot(out.flex_deg, out.A_mean, 'k-o', 'LineWidth',1.8, ...
         'MarkerFaceColor','k', 'MarkerSize',5, 'DisplayName','MC mean');
    xlabel('Knee flexion (deg)'); ylabel('Contact area (mm^2)');
    title(sprintf('%s: contact area with optical-tracking uncertainty (N=%d)', ...
        out.name, nTrials));
    legend('Location','best');
    exportgraphics(fig, outPng, 'Resolution', 200); close(fig);
end

% -------------------------------------------------------------------------
function plotHeatmap(F, V, faceProb, titleStr, outPng)
% Per-face contact-probability heat map on a 3D surface, two viewpoints.
    fig = figure('Color','w','Position',[60 60 1100 520], 'Visible','off');
    views = {[ -40 20], [140 20]};   % two opposing views
    for vv = 1:2
        subplot(1,2,vv);
        patch('Faces',F, 'Vertices',V, 'FaceVertexCData',faceProb, ...
              'FaceColor','flat', 'EdgeColor','none');
        axis equal off; view(views{vv}); camlight headlight; lighting gouraud;
        material dull; caxis([0 1]);
        if vv==1, title(titleStr, 'Interpreter','none'); end
    end
    try, colormap(turbo); catch, colormap(jet); end
    cb = colorbar('Position',[0.93 0.15 0.015 0.7]);
    cb.Label.String = 'P(face in contact)';
    exportgraphics(fig, outPng, 'Resolution', 200); close(fig);
end

% -------------------------------------------------------------------------
function N = faceNormalsFromFV(F,V)
    v1 = V(F(:,1),:); v2 = V(F(:,2),:); v3 = V(F(:,3),:);
    N = cross(v2 - v1, v3 - v1, 2);
    nrm = sqrt(sum(N.^2,2)); nrm(nrm==0) = 1;
    N = N ./ nrm;
end

% -------------------------------------------------------------------------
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
    assert(~isempty(stylusKey), ...
        'No stylus/probe body in %s. Bodies: %s', fname, strjoin(fns, ', '));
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

% -------------------------------------------------------------------------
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
            Q = raw(:, c:c+3); Pxyz = raw(:, c+4:c+6);
            nF = size(Q,1); T = nan(4,4,nF);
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

% -------------------------------------------------------------------------
function R = quat2rotmScalarFirst(q)
    q = q(:)'; q = q/norm(q);
    w=q(1); x=q(2); y=q(3); z=q(4);
    R = [1-2*(y^2+z^2),  2*(x*y-z*w),  2*(x*z+y*w);
         2*(x*y+z*w),    1-2*(x^2+z^2), 2*(y*z-x*w);
         2*(x*z-y*w),    2*(y*z+x*w),  1-2*(x^2+y^2)];
end