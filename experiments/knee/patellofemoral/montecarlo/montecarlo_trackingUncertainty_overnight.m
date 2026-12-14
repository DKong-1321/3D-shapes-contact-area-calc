% montecarlo_trackingUncertainty_heatmap.m   (OVERNIGHT CONFIG)
% -------------------------------------------------------------------------
% Monte Carlo sensitivity analysis of patellofemoral contact area and
% contact LOCATION with respect to optical-tracking uncertainty.
%
% FLEXION (updated to match the contact-area pipeline):
%   MMO-10, MMO-11 : 'native'        -> real TF flexion from <name>_Native.mat col 1
%   MMO-09         : 'motion_calib'  -> femur-vs-tibia motion flexion, calibrated
%                                       against MMO-10 (a,b learned once at startup).
%   All specimens are offset so the most-extended pose reads 0 deg.
%
%   SAMPLING (option B): instead of evenly-spaced FRAMES with a fabricated
%   0..120 linear angle, we now pick the frames whose REAL flexion is closest
%   to an evenly-spaced set of TARGET ANGLES, so the MC curve is sampled
%   uniformly in flexion. Everything downstream (noise model, DOF sweep,
%   outputs) is unchanged.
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
contactFcn      = @computeContactArea_STS_hybrid;
tol             = 1.5;          % mm proximity tolerance
maxFlexionDeg   = 40;          % UPPER CAP on target angles (real range may be lower)
nSamples        = 20;          % evenly-spaced TARGET ANGLES per specimen
right_knee      = false;
stylusTipOffset = [0 0 0];
% --- Monte Carlo settings ---
nTrials    = 300;
rngSeed    = 42;
noiseModePerFrame = false;
applyNoiseFemur   = true;
applyNoisePatella = true;
% --- Per-DOF noise (1 sigma), Grood-Suntay joint frame. ---
% Order: [medial_shift  anterior  superior  flexion  medial_rot  lateral_tilt]
%        [    mm           mm        mm        deg       deg          deg      ]
sigma_medshift_mm = 0.34;
sigma_anterior_mm = 1.43;
sigma_superior_mm = 0.40;
sigma_flexion_deg = 0.00;   % HELD FIXED
sigma_medrot_deg  = 0.56;
sigma_lattilt_deg = 2.22;
sigmas = [sigma_medshift_mm sigma_anterior_mm sigma_superior_mm ...
          sigma_flexion_deg  sigma_medrot_deg  sigma_lattilt_deg];
% --- flexion-source options ---
FLEX_COL           = 1;        % Native column with TF flexion (deg)
TIB_FLEX_AXIS      = 'x';      % rotation axis for motion-derived flexion
zeroFlexionAtStart = true;     % most-extended pose -> 0 deg
nativeSearchDirs   = { fullfile(projectRoot,'kinematics'), fullfile(projectRoot,'native'), ...
                       fullfile(projectRoot,'data'), projectRoot };
maxFrameCap        = containers.Map({'MMO-09'}, {3600});   % per-NAME frame cap
% --- DOF sensitivity settings ---
doDofSensitivity = true;
dofAllSpecimens  = true2;
nTrialsDof       = 150;

%% ---- Per-specimen config ----
% Added: flexSource, nativeMat, tib_med/lat/dist (tib used only for motion_calib
% and for the MMO-10 calibration anchor).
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
        'fid_motion',    '144', 'minFrame', 1, 'maxFrame', 201, ...
        'flexSource','motion_calib', 'nativeMat','MMO-09_Native.mat', ...
        'tib_med','140','tib_lat','141','tib_dist','142' ), ...
    struct( ...
        'name',          'MMO-10', ...
        'kinSubdirs',    {{ '10.MMO10', 'MMO-10_2024_10_17_105748' }}, ...
        'femurStl',      'MMO10_FemurModel_Coordinate.stl', ...
        'patellaStl',    'MMO10_PatellaModel.stl', ...
        'stem',          'MMO-10_2024_10_17_105748', ...
        'fid_femur_prox','001', 'fid_femur_med', '002', 'fid_femur_lat', '003', ...
        'fid_pat_med',   '009', 'fid_pat_lat',   '007', ...
        'fid_pat_dist',  '012', 'fid_pat_prox',  '011', ...
        'fid_motion',    '019', 'minFrame', 250, 'maxFrame', 801, ...
        'flexSource','native', 'nativeMat','MMO-10_Native.mat', ...
        'tib_med','015','tib_lat','016','tib_dist','017' ), ...
    struct( ...
        'name',          'MMO-11', ...
        'kinSubdirs',    {{ '11.MMO11', 'MMO-11_2024_10_29_104837' }}, ...
        'femurStl',      'MMO11-FemurModel.stl', ...
        'patellaStl',    'MMO11-PatellaModel.stl', ...
        'stem',          'MMO-11_2024_10_29_104837', ...
        'fid_femur_prox','001', 'fid_femur_med', '002', 'fid_femur_lat', '005', ...
        'fid_pat_med',   '004', 'fid_pat_lat',   '007', ...
        'fid_pat_dist',  '008', 'fid_pat_prox',  '009', ...
        'fid_motion',    '015', 'minFrame', 1, 'maxFrame', 251, ...
        'flexSource','native', 'nativeMat','MMO-11_Native.mat', ...
        'tib_med','','tib_lat','','tib_dist','' ) ...
};

rng(rngSeed);

% bundle flexion options so prepareSpecimen has a tidy signature
flexOpts = struct('FLEX_COL',FLEX_COL,'TIB_FLEX_AXIS',TIB_FLEX_AXIS, ...
                  'zeroFlexionAtStart',zeroFlexionAtStart, ...
                  'nativeSearchDirs',{nativeSearchDirs},'maxFrameCap',maxFrameCap, ...
                  'projectRoot',projectRoot);

%% =================== CALIBRATION (once, on MMO-10) ====================
calIdx = find(cellfun(@(c) strcmpi(c.name,'MMO-10'), specimens), 1);
cal = struct('a',1,'b',0,'rmse',NaN,'r',NaN);
if ~isempty(calIdx)
    try
        sc = specimens{calIdx};
        kinDirCal = resolveKinDir(projectRoot, sc);
        cal = buildCalibration(sc, kinDirCal, flexOpts, right_knee, stylusTipOffset);
        fprintf('[calibration] MMO-10: a=%+d  b=%+.2f deg  r=%.3f  RMSE=%.2f deg\n', ...
                cal.a, cal.b, cal.r, cal.rmse);
        if ~(cal.r > 0.97)
            warning('Calibration r=%.3f is low; MMO-09 flexion may be unreliable.', cal.r);
        end
    catch ME
        warning('Calibration failed (%s). MMO-09 falls back to raw motion flexion.', ME.message);
    end
end
flexOpts.cal = cal;

%% =========================== LOOP OVER SPECIMENS ======================
allResults = struct([]);
allFlex    = {};
allMean    = {};
allNames   = {};

for sIdx = 1:numel(specimens)
    s = specimens{sIdx};
    fprintf('\n========================================================\n');
    fprintf(' Specimen %d/%d: %s   tol=%.2f mm   nTrials=%d   nSamples=%d  (flexSource=%s)\n', ...
        sIdx, numel(specimens), s.name, tol, nTrials, nSamples, s.flexSource);
    fprintf('========================================================\n');

    kinDir = resolveKinDir(projectRoot, s);
    if isempty(kinDir)
        warning('Could not locate kinematics dir for %s. Skipping.', s.name); continue;
    end
    femurStl   = fullfile(modelDir, s.femurStl);
    patellaStl = fullfile(modelDir, s.patellaStl);
    if exist(femurStl,'file')~=2 || exist(patellaStl,'file')~=2
        warning('STL(s) missing for %s. Skipping.', s.name); continue;
    end
    fprintf('  kinDir  : %s\n  femur   : %s\n  patella : %s\n', kinDir, femurStl, patellaStl);

    try
        prep = prepareSpecimen(s, kinDir, femurStl, patellaStl, ...
                               maxFlexionDeg, nSamples, right_knee, stylusTipOffset, flexOpts);

        out = simulateMC(prep, tol, sigmas, nTrials, true, contactFcn, ...
                         noiseModePerFrame, applyNoiseFemur, applyNoisePatella);
        out.name = s.name;

        save(fullfile(outDir, sprintf('mc_partial_%s_%s.mat', s.name, stamp)), 'out', '-v7.3');

        plotAreaBand(out, nTrials, fullfile(outDir, sprintf('mc_contactArea_%s.png', s.name)));

        if out.haveHeatmap
            plotHeatmap(out.F_pat, out.V_pat, out.patProb, ...
                sprintf('%s patella: contact probability (N=%d trials)', s.name, nTrials), ...
                fullfile(outDir, sprintf('mc_heatmap_patella_%s.png', s.name)));
            plotHeatmap(out.F_fem, out.V_fem, out.femProb, ...
                sprintf('%s femur: contact probability (N=%d trials)', s.name, nTrials), ...
                fullfile(outDir, sprintf('mc_heatmap_femur_%s.png', s.name)));
        else
            warning(['%s: contact function did not return a face mask, so heat maps ', ...
                'were skipped.'], s.name);
        end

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
if doDofSensitivity
    if dofAllSpecimens, dofList = 1:numel(allResults); else, dofList = 1; end
    dofNames = {'tx','ty','tz','rx','ry','rz'};
    pctAll   = nan(6, numel(dofList));

    for jj = 1:numel(dofList)
        si = dofList(jj);
        thisName = allResults(si).name;
        fprintf('\n=== DOF sensitivity (specimen %s) ===\n', thisName);

        idxCfg  = find(cellfun(@(c) strcmp(c.name, thisName), specimens), 1);
        sc      = specimens{idxCfg};
        kinDirC = resolveKinDir(projectRoot, sc);
        prepC   = prepareSpecimen(sc, kinDirC, ...
            fullfile(modelDir, sc.femurStl), fullfile(modelDir, sc.patellaStl), ...
            maxFlexionDeg, nSamples, right_knee, stylusTipOffset, flexOpts);

        stdReduction = nan(6,1);
        for d = 1:6
            sigmaTest = sigmas; sigmaTest(d) = 0;
            od = simulateMC(prepC, tol, sigmaTest, nTrialsDof, false, contactFcn, ...
                            noiseModePerFrame, applyNoiseFemur, applyNoisePatella);
            stdReduction(d) = mean(od.A_std, 'omitnan');
            fprintf('  without %s noise: mean SD = %.2f mm^2\n', dofNames{d}, stdReduction(d));
        end

        baselineStd  = mean(allResults(si).A_std, 'omitnan');
        pct          = 100 * (baselineStd - stdReduction) / baselineStd;
        pctAll(:,jj) = pct;

        allResults(si).dof_pct          = pct;
        allResults(si).dof_stdReduction = stdReduction;
        allResults(si).dof_baselineStd  = baselineStd;
        allResults(si).dof_names        = dofNames;

        fig = figure('Color','w','Position',[60 60 900 500], 'Visible','off');
        bar(categorical(dofNames, dofNames), pct, 'FaceColor',[0.3 0.5 0.8], 'EdgeColor','k');
        grid on; box on; ylabel('% of total contact-area variance');
        title(sprintf('DOF sensitivity: dominant tracking noise (%s)', thisName));
        exportgraphics(fig, fullfile(outDir, ...
            sprintf('mc_dof_sensitivity_%s.png', thisName)), 'Resolution', 200);
        close(fig);
    end
    save(fullfile(outDir, sprintf('mc_dofSensitivity_%s.mat', stamp)), ...
         'pctAll','dofNames','dofList','nTrialsDof');
else
    pctAll = []; dofNames = {}; dofList = []; %#ok<NASGU>
end

%% =========================== SAVE EVERYTHING ==========================
cfg = struct();
cfg.stamp             = stamp;
cfg.tol               = tol;
cfg.maxFlexionDeg     = maxFlexionDeg;
cfg.nSamples          = nSamples;
cfg.nTrials           = nTrials;
cfg.nTrialsDof        = nTrialsDof;
cfg.rngSeed           = rngSeed;
cfg.noiseModePerFrame = noiseModePerFrame;
cfg.applyNoiseFemur   = applyNoiseFemur;
cfg.applyNoisePatella = applyNoisePatella;
cfg.right_knee        = right_knee;
cfg.stylusTipOffset   = stylusTipOffset;
cfg.sigmas            = sigmas;
cfg.sigmaLabels       = {'medshift_mm','anterior_mm','superior_mm','flexion_deg','medrot_deg','lattilt_deg'};
cfg.contactFcn        = func2str(contactFcn);
cfg.doDofSensitivity  = doDofSensitivity;
cfg.dofAllSpecimens   = dofAllSpecimens;
cfg.projectRoot       = projectRoot;
cfg.outDir            = outDir;
cfg.calibration       = cal;

resultsFile = fullfile(outDir, sprintf('mc_results_%s.mat', stamp));
save(resultsFile, ...
     'allResults', 'cfg', 'specimens', ...
     'pctAll', 'dofNames', 'dofList', ...
     'nTrials', 'nTrialsDof', 'tol', 'sigmas', 'nSamples', 'maxFlexionDeg', ...
     'noiseModePerFrame', 'applyNoiseFemur', 'applyNoisePatella', 'rngSeed', ...
     'cal', '-v7.3');
fprintf('\nAll done. Full dataset saved to:\n  %s\n', resultsFile);
fprintf('Per-specimen checkpoints: mc_partial_<name>_%s.mat in %s\n', stamp, outDir);


%% =========================================================================
%% ============================ LOCAL FUNCTIONS ============================
%% =========================================================================

function kinDir = resolveKinDir(projectRoot, s)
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
                                maxFlexionDeg, nSamples, right_knee, stylusTipOffset, flexOpts)
% Load meshes, build anatomical frames, read tracker poses, compute REAL
% flexion per frame, then pick the frames closest to evenly-spaced target
% angles (option B). Independent of MC noise, so computed once per specimen.

    [F_fem, V_fem] = loadStlMesh(femurStl,   'femur');
    [F_pat, V_pat] = loadStlMesh(patellaStl, 'patella');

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

    motionCsv = fullfile(kinDir, sprintf('%s_%s_6d.csv', s.stem, s.fid_motion));
    assert(exist(motionCsv,'file')==2, 'Motion CSV not found: %s', motionCsv);
    M = readRigidBodyPoses(motionCsv);
    nFrames = size(M.Femur.T, 3);

    % --- usable frame range (apply per-name cap, e.g. MMO-09 -> 3600) ---
    fLast = nFrames;
    if isKey(flexOpts.maxFrameCap, s.name)
        fLast = min(fLast, flexOpts.maxFrameCap(s.name));
        fprintf('  (flexion search capped to first %d frames)\n', fLast);
    end
    allFrames = (1:fLast)';

    % --- REAL flexion per frame (per source) ---
    switch lower(s.flexSource)
        case 'native'
            nativeFile = locateNative(flexOpts.projectRoot, flexOpts.nativeSearchDirs, kinDir, s.nativeMat);
            assert(~isempty(nativeFile), 'Native required but not found for %s.', s.name);
            fN = readNativeFlex(nativeFile, flexOpts.FLEX_COL);
            fi = min(max(allFrames,1), numel(fN));
            flexAll = fN(fi);
        case 'motion_calib'
            assert(isfield(M,'Tibia'), '%s: motion_calib needs a Tibia body.', s.name);
            tL_med  = digitiseLandmark(kinDir, s.stem, s.tib_med,  'Tibia', stylusTipOffset);
            tL_lat  = digitiseLandmark(kinDir, s.stem, s.tib_lat,  'Tibia', stylusTipOffset);
            tL_dist = digitiseLandmark(kinDir, s.stem, s.tib_dist, 'Tibia', stylusTipOffset);
            Ttib_anat = defineBodyFixedFrameTibia(tL_med, tL_lat, tL_dist, right_knee);
            fRaw = flexionFromMotionTF(M, trackerT_anat_fem, Ttib_anat, allFrames, flexOpts.TIB_FLEX_AXIS);
            flexAll = flexOpts.cal.a*fRaw + flexOpts.cal.b;
        otherwise
            error('Unknown flexSource: %s', s.flexSource);
    end
    flexAll = flexAll(:);
    if flexOpts.zeroFlexionAtStart
        ref = min(flexAll, [], 'omitnan');
        if ~isempty(ref) && isfinite(ref), flexAll = flexAll - ref; end
    end

    % only frames with finite flexion AND finite femur/patella poses are eligible
    eligible = isfinite(flexAll);
    for k = 1:fLast
        if ~eligible(k), continue; end
        if any(~isfinite(reshape(M.Femur.T(:,:,k),[],1))) || ...
           any(~isfinite(reshape(M.Patella.T(:,:,k),[],1)))
            eligible(k) = false;
        end
    end
    assert(any(eligible), '%s: no eligible frames with finite flexion+poses.', s.name);

    % --- target angles, evenly spaced over the achievable range ---
    maxAng = min(maxFlexionDeg, floor(max(flexAll(eligible))));
    maxAng = max(maxAng, 1);
    targets = linspace(0, maxAng, nSamples);

    % --- pick the eligible frame whose real flexion is closest to each target ---
    eligIdx  = find(eligible);
    eligFlex = flexAll(eligIdx);
    chosen   = nan(numel(targets),1);
    for tIx = 1:numel(targets)
        [~, j] = min(abs(eligFlex - targets(tIx)));
        chosen(tIx) = eligIdx(j);
    end
    % de-duplicate frames (two targets may snap to the same frame) and sort by flexion
    frameIdx = unique(chosen, 'stable');
    [flex_deg, ord] = sort(flexAll(frameIdx));
    frameIdx = frameIdx(ord);
    nA = numel(frameIdx);
    fprintf('  REAL flexion: picked %d frames spanning %.1f .. %.1f deg (targets 0..%.0f)\n', ...
            nA, min(flex_deg), max(flex_deg), maxAng);

    % --- body geometry caches ---
    femBody = buildBodyStruct(F_fem, V_fem);
    femBody.faceNormals = faceNormalsFromFV(F_fem, V_fem);
    femBody.bbox        = [min(V_fem); max(V_fem)]';
    patBody = buildBodyStruct(F_pat, V_pat);
    patBody.faceNormals = faceNormalsFromFV(F_pat, V_pat);
    patBody.bbox        = [min(V_pat); max(V_pat)]';

    prep.s          = s;
    prep.F_pat      = F_pat;   prep.V_pat = V_pat;
    prep.F_fem      = F_fem;   prep.V_fem = V_fem;
    prep.femBody    = femBody; prep.patBody = patBody;
    prep.cPat0      = patBody.centroids; prep.areaPat0 = patBody.areas; prep.NormPat0 = patBody.faceNormals;
    prep.cFem0      = femBody.centroids; prep.areaFem0 = femBody.areas; prep.NormFem0 = femBody.faceNormals;
    prep.trackerT_anat_fem = trackerT_anat_fem;
    prep.trackerT_anat_pat = trackerT_anat_pat;
    prep.flex_deg   = flex_deg(:);
    prep.frameIdx   = frameIdx(:);
    prep.nA         = nA;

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
function cal = buildCalibration(s, kinDir, flexOpts, right_knee, stylusTipOffset)
% Learn motion->Native [a,b] from MMO-10 (tibia landmarks + trusted Native).
    assert(~isempty(kinDir), 'Calibration: no kin dir for %s', s.name);
    nativeFile = locateNative(flexOpts.projectRoot, flexOpts.nativeSearchDirs, kinDir, s.nativeMat);
    assert(~isempty(nativeFile), 'Calibration: no Native for %s', s.name);

    M = readRigidBodyPoses(fullfile(kinDir, sprintf('%s_%s_6d.csv', s.stem, s.fid_motion)));
    assert(isfield(M,'Tibia'), 'Calibration: no Tibia body for %s', s.name);

    fL_med =digitiseLandmark(kinDir,s.stem,s.fid_femur_med, 'Femur',stylusTipOffset);
    fL_lat =digitiseLandmark(kinDir,s.stem,s.fid_femur_lat, 'Femur',stylusTipOffset);
    fL_prox=digitiseLandmark(kinDir,s.stem,s.fid_femur_prox,'Femur',stylusTipOffset);
    tL_med =digitiseLandmark(kinDir,s.stem,s.tib_med, 'Tibia',stylusTipOffset);
    tL_lat =digitiseLandmark(kinDir,s.stem,s.tib_lat, 'Tibia',stylusTipOffset);
    tL_dist=digitiseLandmark(kinDir,s.stem,s.tib_dist,'Tibia',stylusTipOffset);
    [Tfem_anat,~]=defineBodyFixedFrameFemur_v2(fL_med(:)',fL_lat(:)',fL_prox(:)',right_knee);
    Ttib_anat=defineBodyFixedFrameTibia(tL_med,tL_lat,tL_dist,right_knee);

    nFrames=size(M.Femur.T,3);
    fM = flexionFromMotionTF(M, Tfem_anat, Ttib_anat, (1:nFrames)', flexOpts.TIB_FLEX_AXIS);
    fN = readNativeFlex(nativeFile, flexOpts.FLEX_COL);
    nC=min(numel(fM),numel(fN)); fM=fM(1:nC); fN=fN(1:nC);
    ok=isfinite(fM)&isfinite(fN); fM=fM(ok); fN=fN(ok);
    assert(numel(fM)>10,'Calibration: too few overlapping finite frames.');

    best=struct('a',1,'b',0,'rmse',inf,'r',0);
    for a=[1 -1]
        b=mean(fN-a*fM); pred=a*fM+b;
        rmse=sqrt(mean((fN-pred).^2)); r=corrSafe(fN,pred);
        if rmse<best.rmse, best=struct('a',a,'b',b,'rmse',rmse,'r',r); end
    end
    cal=best;
end

% -------------------------------------------------------------------------
function Ttib = defineBodyFixedFrameTibia(tL_med, tL_lat, tL_dist, right_knee)
    tL_med=tL_med(:)'; tL_lat=tL_lat(:)'; tL_dist=tL_dist(:)';
    e1=tL_lat-tL_med; e1=e1/norm(e1);
    midML=0.5*(tL_med+tL_lat); up=midML-tL_dist; up=up/norm(up);
    e2=up-(up*e1')*e1; e2=e2/norm(e2);
    e3=cross(e1,e2); e3=e3/norm(e3);
    e1=cross(e2,e3); e1=e1/norm(e1);
    if right_knee, e1=-e1; e3=-e3; end
    Ttib=eye(4); Ttib(1:3,1:3)=[e1(:),e2(:),e3(:)]; Ttib(1:3,4)=midML(:);
end

function flexRaw = flexionFromMotionTF(M, Tfem_anat, Ttib_anat, frameIdx, axisChar)
    if nargin<5, axisChar='x'; end
    frameIdx=frameIdx(:); n=numel(frameIdx); flexRaw=nan(n,1);
    for k=1:n
        f=frameIdx(k); Tf=M.Femur.T(:,:,f); Tt=M.Tibia.T(:,:,f);
        if any(~isfinite(Tf(:)))||any(~isfinite(Tt(:))), continue; end
        wFem=Tf*Tfem_anat; wTib=Tt*Ttib_anat;
        tibT_fem=wTib\wFem; R=tibT_fem(1:3,1:3);
        switch lower(axisChar)
            case 'y', flexRaw(k)=atan2d(R(1,3),R(1,1));
            case 'z', flexRaw(k)=atan2d(R(2,1),R(1,1));
            otherwise, flexRaw(k)=atan2d(R(3,2),R(3,3));
        end
    end
end

function fN = readNativeFlex(nativeFile, FLEX_COL)
    S=load(nativeFile); fn=fieldnames(S); raw=S.(fn{1});
    if iscell(raw), Mmat=raw{1}; elseif isstruct(raw), sf=fieldnames(raw); Mmat=raw.(sf{1}); else, Mmat=raw; end
    Mmat=double(Mmat);
    assert(size(Mmat,2)>=FLEX_COL,'Native has %d cols; FLEX_COL=%d invalid.',size(Mmat,2),FLEX_COL);
    fN=Mmat(:,FLEX_COL);
end

function nativeFile = locateNative(projectRoot, nativeSearchDirs, kinDir, nativeMat) %#ok<INUSL>
    cand = [ cellfun(@(d) fullfile(d,nativeMat), nativeSearchDirs,'uni',0), {fullfile(kinDir,nativeMat)} ];
    nativeFile='';
    for k=1:numel(cand), if exist(cand{k},'file')==2, nativeFile=cand{k}; return; end, end
end

function r = corrSafe(a,b)
    if numel(a)<3, r=NaN; return; end
    c=corrcoef(a,b); r=c(1,2);
end

% -------------------------------------------------------------------------
function out = simulateMC(prep, tol, sigmas, nTrials, doHeatmap, contactFcn, ...
                          perFrame, applyFem, applyPat)
    nA   = prep.nA;
    F_pat = prep.F_pat; V_pat0 = prep.V_pat; cPat0 = prep.cPat0;
    areaPat0 = prep.areaPat0; NormPat0 = prep.NormPat0;
    F_fem = prep.F_fem; V_fem0 = prep.V_fem; cFem0 = prep.cFem0;
    areaFem0 = prep.areaFem0; NormFem0 = prep.NormFem0;
    femBody = prep.femBody; patBody = prep.patBody;

    A_trials = nan(nA, nTrials);

    if ~perFrame
        noiseFem = nan(nTrials,6); noisePat = nan(nTrials,6);
    else
        noiseFem = []; noisePat = [];
    end

    patHit = zeros(size(F_pat,1),1); femHit = zeros(size(F_fem,1),1);
    nObsPat = 0; nObsFem = 0;
    haveHeatmap = doHeatmap;

    optMask = struct('returnMask', true);

    tStart = tic;
    for t = 1:nTrials
        if ~perFrame
            nv = sigmas(:)'.*randn(1,6);
            dT_GS = noiseTransformFromVec(nv);
            noisePat(t,:) = nv;  noiseFem(t,:) = zeros(1,6);
        end

        for k = 1:nA
            Tfem_track = prep.Tfem(:,:,k);
            Tpat_track = prep.Tpat(:,:,k);
            if any(~isfinite(Tfem_track(:))) || any(~isfinite(Tpat_track(:)))
                continue;
            end

            if perFrame
                nv = sigmas(:)'.*randn(1,6);
                dT_GS = noiseTransformFromVec(nv);
            end

            wT_anatFem = Tfem_track * prep.trackerT_anat_fem;
            wT_anatPat = Tpat_track * prep.trackerT_anat_pat;

            femT_pat = wT_anatFem \ wT_anatPat;
            femT_pat = dT_GS * femT_pat;

            R_fp = femT_pat(1:3,1:3); t_fp = femT_pat(1:3,4)';
            Vp_in_fem   = V_pat0   * R_fp' + t_fp;
            cPat_in_fem = cPat0    * R_fp' + t_fp;
            Npat_in_fem = NormPat0 * R_fp';

            patT_fem = inv(femT_pat);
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
                resA = callContact(contactFcn, femBody, slaveA, tol, optMask);
                resB = callContact(contactFcn, patBody, slaveB, tol, optMask);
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
        out.patProb = patHit / max(nObsPat,1);
        out.femProb = femHit / max(nObsFem,1);
    else
        out.patProb = zeros(size(F_pat,1),1);
        out.femProb = zeros(size(F_fem,1),1);
    end
    out.patHit = patHit; out.femHit = femHit;
    out.nObsPat = nObsPat; out.nObsFem = nObsFem;

    out.noiseFem  = noiseFem;
    out.noisePat  = noisePat;
    out.noiseCols = {'medshift_mm','anterior_mm','superior_mm','flexion_deg','medrot_deg','lattilt_deg'};
    out.frameIdx  = prep.frameIdx(:);
    out.Tfem      = prep.Tfem;
    out.Tpat      = prep.Tpat;
    out.sigmas    = sigmas;
    out.perFrame  = perFrame;
    out.nTrials   = nTrials;
end

% -------------------------------------------------------------------------
function res = callContact(fcn, master, slave, tol, optMask)
    try
        res = fcn(master, slave, tol, optMask);
    catch
        res = fcn(master, slave, tol);
    end
    if ~isstruct(res)
        A = res; res = struct('contactArea', A, 'contactMask', []);
    end
    if ~isfield(res,'contactArea'), res.contactArea = NaN; end
    if ~isfield(res,'contactMask'), res.contactMask = []; end
end

function m = getMask(res, nFaces)
    cm = res.contactMask;
    if isempty(cm), m = []; return; end
    cm = logical(cm(:));
    if numel(cm) ~= nFaces, m = []; return; end
    m = double(cm);
end

% -------------------------------------------------------------------------
function dT = noiseTransformFromVec(nv)
% Build a 4x4 noise transform from a 6-DOF vector in the Grood-Suntay frame:
% nv = [medshift ant sup (mm)  flexion medrot lattilt (deg)].
    tx = nv(1); ty = nv(2); tz = nv(3);
    rx = deg2rad(nv(4)); ry = deg2rad(nv(5)); rz = deg2rad(nv(6));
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
    fig = figure('Color','w','Position',[60 60 1100 520], 'Visible','off');
    views = {[ -40 20], [140 20]};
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