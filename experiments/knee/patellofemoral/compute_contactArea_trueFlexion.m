% compute_contactArea_multiSpecimen_allFrames_binned.m
% -------------------------------------------------------------------------
% Patellofemoral contact area vs knee flexion, all three specimens on one axis.
%
% Difference from the windowed version:
%   * Runs over EVERY frame of the capture (all flexion-extension cycles),
%     not just one hand-picked up-ramp.
%   * The real tibiofemoral flexion of each frame is read from "<name>_Native.mat"
%     (column 1).  Because the rig sweeps up and down several times, each
%     flexion angle is visited many times, so contact area is AVERAGED within
%     flexion bins:
%        - per specimen: mean contact area in each flexion bin (across all cycles)
%        - across specimens: mean of the three per-specimen binned curves
%   * All three specimens + the mean are plotted on the same axis.
%
% *_Native.mat layout (1x1 cell wrapping an N x 12 double; access S.Native{1}):
%   col 1 = tibiofemoral flexion (deg)  <-- x-axis    (CONFIRM against your export)
%   col 2..6  = rest of tibiofemoral 6-DOF
%   col 7..12 = patellofemoral 6-DOF
% Row index == motion-frame index.
%
% Flexion offset: each specimen is shifted so its most-extended pose reads
% 0 deg (a single per-specimen constant subtracted from every frame), so the
% flexion axis never goes below 0.  Toggle with zeroFlexionAtStart.
% -------------------------------------------------------------------------

clear; clc; close all;

%% ============================ SETTINGS ==================================
projectRoot = project_root();
if isempty(projectRoot), projectRoot = pwd; end

modelDir = fullfile(projectRoot, 'model');
outDir   = fullfile(projectRoot, 'out_PFcontact');
if ~exist(outDir,'dir'), mkdir(outDir); end
stamp = datestr(now,'yyyymmdd_HHMMSS');

% Global contact parameters
tol             = 1.5;
right_knee      = false;
stylusTipOffset = [0 0 0];

% ----------------------- full-capture + binning options -------------------
useFullCapture  = true;        % true  = ignore minFrame/maxFrame, use every frame
                               % false = revert to the windowed [minFrame,maxFrame]
frameStep       = 1;           % process every Nth frame (1 = all frames).
                               %   Bins average dozens of frames each, so 2-3 is
                               %   almost lossless and 2-3x faster if needed.
binWidth        = 2;           % flexion bin width (deg) used for averaging
flexRange       = [-Inf Inf];  % optional clip of the flexion axis, e.g. [0 95]
printEvery      = 100;         % console progress cadence (frames)

% ----------------------- flexion-from-Native options ----------------------
FLEX_COL            = 1;        % column of Native holding tibiofemoral flexion (deg)
matFrameMode        = 'direct'; % 'direct' = row index equals motion-frame index
                                % 'normalized' = map by fraction of the capture
zeroFlexionAtStart  = true;     % true  = shift each specimen so its most-extended pose
                                %         reads 0 deg (flexion never goes below 0); one
                                %         per-specimen constant added to every frame.
                                % false = leave the raw rig-reported angle.

% ----------------------- mean / error-bar options -------------------------
meanErrorMode = 'std';         % 'std'     = across-specimen SD at each flexion bin
                               % 'percent' = fixed +/- errPct of the mean (old style)
errPct        = 11;            % used only when meanErrorMode = 'percent'

% Where to look for the *_Native.mat files (first hit wins).
nativeSearchDirs = { ...
    fullfile(projectRoot, 'kinematics'), ...
    fullfile(projectRoot, 'native'), ...
    fullfile(projectRoot, 'data'), ...
    projectRoot };

% ============ POSTER FONT / LINE SETTINGS ============
posterFont.title    = 30;
posterFont.label    = 32;
posterFont.tick     = 28;
posterFont.legend   = 26;
posterFont.weight   = 'bold';
posterLine.width    = 3.8;
posterLine.meanWidth= 5.0;
posterLine.marker   = 9;
posterLegendLoc     = 'northeast';
% =====================================================

specimens = { ...
    struct( ...
        'name',          'MMO-09', ...
        'nativeMat',     'MMO-09_Native.mat', ...
        'kinSubdirs',    {{ '9.MMO09', 'MMO-09_2025_01_23_154551' }}, ...
        'femurStl',      'MMO09_FemurModel_Coordinate.stl', ...
        'patellaStl',    'MMO09_PatellaModel.stl', ...
        'stem',          'MMO-09_2025_01_23_154551', ...
        'fid_femur_prox','128', 'fid_femur_med','129', 'fid_femur_lat','133', ...
        'fid_pat_med','131', 'fid_pat_lat','135', 'fid_pat_dist','137', 'fid_pat_prox','136', ...
        'fid_motion','144', 'minFrame',1, 'maxFrame',201), ...
    struct( ...
        'name',          'MMO-10', ...
        'nativeMat',     'MMO-10_Native.mat', ...
        'kinSubdirs',    {{ '10.MMO10', 'MMO-10_2024_10_17_105748' }}, ...
        'femurStl',      'MMO10_FemurModel_Coordinate.stl', ...
        'patellaStl',    'MMO10_PatellaModel.stl', ...
        'stem',          'MMO-10_2024_10_17_105748', ...
        'fid_femur_prox','001', 'fid_femur_med','002', 'fid_femur_lat','003', ...
        'fid_pat_med','009', 'fid_pat_lat','007', 'fid_pat_dist','012', 'fid_pat_prox','011', ...
        'fid_motion','019', 'minFrame',250, 'maxFrame',801), ...
    struct( ...
        'name',          'MMO-11', ...
        'nativeMat',     'MMO-11_Native.mat', ...
        'kinSubdirs',    {{ '11.MMO11', 'MMO-11_2024_10_29_104837' }}, ...
        'femurStl',      'MMO11-FemurModel.stl', ...
        'patellaStl',    'MMO11-PatellaModel.stl', ...
        'stem',          'MMO-11_2024_10_29_104837', ...
        'fid_femur_prox','001', 'fid_femur_med','002', 'fid_femur_lat','005', ...
        'fid_pat_med','004', 'fid_pat_lat','007', 'fid_pat_dist','008', 'fid_pat_prox','009', ...
        'fid_motion','015', 'minFrame',1, 'maxFrame',251) ...
};

%% ============================ LOOP ======================================
% allFlexions / allAreas now hold the RAW per-frame values (not yet binned).
allFlexions = cell(numel(specimens),1);
allAreas    = cell(numel(specimens),1);
allFrames   = cell(numel(specimens),1);
allNames    = cell(numel(specimens),1);

if useFullCapture
    fprintf(['NOTE: processing EVERY frame of all cycles (frameStep=%d). '...
             'This is the slow part; increase frameStep to speed it up.\n'], frameStep);
end

for sIdx = 1:numel(specimens)
    s = specimens{sIdx};
    fprintf('\n========================================================\n');
    fprintf(' Specimen %d / %d: %s  tol=%.2f mm  (useFullCapture=%d, step=%d)\n', ...
        sIdx, numel(specimens), s.name, tol, useFullCapture, frameStep);
    fprintf('========================================================\n');

    % ---- locate kinematics dir -------------------------------------------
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
    fprintf('  kinDir   : %s\n', kinDir);

    % ---- locate the *_Native.mat file ------------------------------------
    nativeFile = '';
    nativeCandidates = [ cellfun(@(d) fullfile(d, s.nativeMat), nativeSearchDirs, 'uni', 0), ...
                         { fullfile(kinDir, s.nativeMat) } ];
    for k = 1:numel(nativeCandidates)
        if exist(nativeCandidates{k},'file')==2, nativeFile = nativeCandidates{k}; break; end
    end
    if isempty(nativeFile)
        warning('Native .mat not found for %s (looking for "%s").', s.name, s.nativeMat);
        continue;
    end
    fprintf('  nativeMat: %s\n', nativeFile);

    % ---- STLs ------------------------------------------------------------
    femurStl   = fullfile(modelDir, s.femurStl);
    patellaStl = fullfile(modelDir, s.patellaStl);
    if exist(femurStl,'file')~=2,   warning('Femur STL missing for %s', s.name);   continue; end
    if exist(patellaStl,'file')~=2, warning('Patella STL missing for %s', s.name); continue; end

    try
        out = processSpecimen(s, kinDir, femurStl, patellaStl, nativeFile, ...
                              FLEX_COL, matFrameMode, zeroFlexionAtStart, ...
                              useFullCapture, frameStep, printEvery, ...
                              tol, right_knee, stylusTipOffset, outDir, stamp);
        allFlexions{sIdx} = out.flexion;
        allAreas{sIdx}    = out.area;
        allFrames{sIdx}   = out.frame;
        allNames{sIdx}    = s.name;
    catch ME
        warning('Specimen %s failed: %s', s.name, ME.message);
        fprintf(2, '%s\n', getReport(ME, 'extended', 'hyperlinks','off'));
    end
end

validIdx = find(~cellfun(@isempty, allAreas));
nValid   = numel(validIdx);
if nValid < 1, error('No specimens produced any data. Nothing to plot.'); end

%% ===================== COMMON FLEXION BINS ==============================
% Build one set of flexion bins shared by every specimen, so the per-specimen
% binned curves line up exactly and the cross-specimen mean is a simple
% column average (no interpolation).
allFlat = [];
for j = 1:nValid
    sIdx = validIdx(j);
    fl = allFlexions{sIdx}(:);  ar = allAreas{sIdx}(:);
    ok = isfinite(fl) & isfinite(ar);
    allFlat = [allFlat; fl(ok)]; %#ok<AGROW>
end
allFlat = allFlat(allFlat >= flexRange(1) & allFlat <= flexRange(2));

gLo = floor(min(allFlat)/binWidth)*binWidth;
gHi = ceil( max(allFlat)/binWidth)*binWidth;
edges   = (gLo:binWidth:gHi)';
centers = edges(1:end-1) + binWidth/2;
nB      = numel(centers);

fprintf('\nFlexion bins: %.0f to %.0f deg in %g-deg steps (%d bins).\n', gLo, gHi, binWidth, nB);

%% ===================== BIN EACH SPECIMEN ================================
binnedMean = nan(nB, numel(specimens));   % mean contact area per bin, per specimen
binnedStd  = nan(nB, numel(specimens));   % within-specimen SD (across cycles)
binnedN    = zeros(nB, numel(specimens)); % # frames contributing to each bin

for j = 1:nValid
    sIdx = validIdx(j);
    [m, sd, n] = binByFlexion(allFlexions{sIdx}, allAreas{sIdx}, edges, flexRange);
    binnedMean(:,sIdx) = m;
    binnedStd(:,sIdx)  = sd;
    binnedN(:,sIdx)    = n;
end

%% ===================== CROSS-SPECIMEN MEAN =============================
meanArea = mean(binnedMean(:,validIdx), 2, 'omitnan');
sdArea   = std( binnedMean(:,validIdx), 0, 2, 'omitnan');   % SD across specimens
nContrib = sum(~isnan(binnedMean(:,validIdx)), 2);

fprintf('Cross-specimen mean computed per flexion bin (omitnan).\n');
if any(nContrib > 0 & nContrib < nValid)
    b1 = centers(find(nContrib>0 & nContrib<nValid, 1));
    fprintf(['  NOTE: some bins (e.g. near %.0f deg) are averaged over fewer '...
             'than %d specimens because a specimen never reaches that flexion.\n'], b1, nValid);
end

%% ============================ CSV OUTPUTS ==============================
% (1) Combined per-specimen binned curves + the MEAN
rows = {};
for j = 1:nValid
    sIdx = validIdx(j);
    for b = 1:nB
        if binnedN(b,sIdx) > 0
            rows(end+1,:) = {allNames{sIdx}, centers(b), binnedMean(b,sIdx), ...
                             binnedStd(b,sIdx), binnedN(b,sIdx)}; %#ok<AGROW>
        end
    end
end
for b = 1:nB
    if nContrib(b) > 0
        rows(end+1,:) = {'MEAN', centers(b), meanArea(b), sdArea(b), nContrib(b)}; %#ok<AGROW>
    end
end
T = cell2table(rows, 'VariableNames', ...
    {'specimen','flexion_bin_deg','A_mean_mm2','A_sd_mm2','nFrames'});
combinedCsv = fullfile(outDir, sprintf('PFcontact_binned_tol%.2fmm_%s_allFrames.csv', tol, stamp));
writetable(T, combinedCsv);
fprintf('\nCombined binned CSV written: %s\n', combinedCsv);

%% ============================ OVERLAY PLOT ============================
fig = figure('Color','w','Position',[100 100 1400 800]);
hold on; grid on; box on;
colors  = lines(numel(specimens));
markers = {'o','s','^'};

% Per-specimen binned (averaged-over-cycles) curves
for sIdx = 1:numel(specimens)
    if all(isnan(binnedMean(:,sIdx))), continue; end
    plot(centers, binnedMean(:,sIdx), ...
        '-', 'Marker', markers{min(sIdx, numel(markers))}, ...
        'LineWidth', posterLine.width, 'MarkerSize', posterLine.marker, ...
        'Color', colors(sIdx,:), 'MarkerFaceColor', colors(sIdx,:), ...
        'DisplayName', allNames{sIdx});
end

% MEAN line (no error bars)
keep = nContrib > 0;
meanLbl = sprintf('MEAN of %d specimens', nValid);
plot(centers(keep), meanArea(keep), ...
    '-o', 'LineWidth', posterLine.meanWidth, 'MarkerSize', posterLine.marker, ...
    'Color', [0 0 0], 'MarkerFaceColor', [0 0 0], ...
    'DisplayName', meanLbl);

set(gca, 'FontSize', posterFont.tick, 'LineWidth', 1.4);
xlabel('Knee flexion (deg)', 'FontSize', posterFont.label, 'FontWeight', posterFont.weight);
ylabel('Contact area (mm^2)', 'FontSize', posterFont.label, 'FontWeight', posterFont.weight);
xlim([floor(min(centers)/5)*5, ceil(max(centers)/5)*5]);
legend('Location', posterLegendLoc, 'Interpreter','none', 'FontSize', posterFont.legend);

overlayPng = fullfile(outDir, sprintf('PFcontact_overlay_tol%.2fmm_%s_allFrames.png', tol, stamp));
exportgraphics(fig, overlayPng, 'Resolution', 200);
fprintf('Overlay plot written: %s\n', overlayPng);


%% =========================================================================
%% Per-specimen worker : compute contact area at every (sampled) frame
%% =========================================================================
function out = processSpecimen(s, kinDir, femurStl, patellaStl, nativeFile, ...
                               FLEX_COL, matFrameMode, zeroFlexionAtStart, ...
                               useFullCapture, frameStep, printEvery, ...
                               tol, right_knee, stylusTipOffset, outDir, stamp)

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

    step = max(1, round(frameStep));
    if useFullCapture
        frameIdx = (1:step:nFrames)';
    else
        fStart = max(1, s.minFrame);
        fEnd   = min(nFrames, s.maxFrame);
        assert(fEnd > fStart, '%s: maxFrame <= minFrame.', s.name);
        frameIdx = (fStart:step:fEnd)';
    end
    nA = numel(frameIdx);

    % Real tibiofemoral flexion at every processed frame
    flexionAngle = flexionFromNative(nativeFile, frameIdx, FLEX_COL, ...
                                     nFrames, matFrameMode, zeroFlexionAtStart);
    flexionAngle = flexionAngle(:);
    fprintf('  %d frames to process; flexion spans %.1f .. %.1f deg\n', ...
            nA, min(flexionAngle), max(flexionAngle));

    % ---- body setup (once) ----
    femBody = buildBodyStruct(F_fem, V_fem);
    femBody.faceNormals = faceNormalsFromFV(F_fem, V_fem);
    femBody.kdtreeFaces = KDTreeSearcher(femBody.centroids);
    femBody.bbox        = [min(V_fem); max(V_fem)]';

    patBody = buildBodyStruct(F_pat, V_pat);
    patBody.faceNormals = faceNormalsFromFV(F_pat, V_pat);
    patBody.kdtreeFaces = KDTreeSearcher(patBody.centroids);
    patBody.bbox        = [min(V_pat); max(V_pat)]';

    V_pat0 = V_pat; cPat0 = patBody.centroids;
    areaPat0 = patBody.areas; NormPat0 = patBody.faceNormals;
    V_fem0 = V_fem; cFem0 = femBody.centroids;
    areaFem0 = femBody.areas; NormFem0 = femBody.faceNormals;

    A_contact = nan(nA, 1);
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

        femT_pat = wT_anatFem \ wT_anatPat;
        R_fp = femT_pat(1:3,1:3); t_fp = femT_pat(1:3,4)';
        Vp_in_fem    = V_pat0   * R_fp' + t_fp;
        cPat_in_fem  = cPat0    * R_fp' + t_fp;
        Npat_in_fem  = NormPat0 * R_fp';

        patT_fem = wT_anatPat \ wT_anatFem;
        R_pf = patT_fem(1:3,1:3); t_pf = patT_fem(1:3,4)';
        Vf_in_pat    = V_fem0   * R_pf' + t_pf;
        cFem_in_pat  = cFem0    * R_pf' + t_pf;
        Nfem_in_pat  = NormFem0 * R_pf';

        slaveA = struct('F',F_pat, 'V',Vp_in_fem, ...
                        'centroids',cPat_in_fem, 'areas',areaPat0, ...
                        'faceNormals',Npat_in_fem, ...
                        'bbox',[min(Vp_in_fem); max(Vp_in_fem)]');
        slaveB = struct('F',F_fem, 'V',Vf_in_pat, ...
                        'centroids',cFem_in_pat, 'areas',areaFem0, ...
                        'faceNormals',Nfem_in_pat, ...
                        'bbox',[min(Vf_in_pat); max(Vf_in_pat)]');

        try
            resA = computeContactArea_STS_hybrid_1(femBody, slaveA, tol);
            resB = computeContactArea_STS_hybrid_1(patBody, slaveB, tol);
            A_contact(k) = 0.5 * (resA.contactArea + resB.contactArea);
        catch ME
            warning('Contact calc failed at frame %d: %s', f, ME.message);
        end

        if mod(k, printEvery) == 0 || k == nA
            fprintf('    %5d/%5d  frame %5d  flex=%6.1f deg  A=%7.2f mm^2  (%.0fs)\n', ...
                k, nA, f, flexionAngle(k), A_contact(k), toc(tStart));
        end
    end

    % Raw per-frame CSV (every processed frame)
    rawCsv = fullfile(outDir, ...
        sprintf('PFcontact_%s_tol%.2fmm_%s_allFrames_raw.csv', s.name, tol, stamp));
    writetable(table(frameIdx, flexionAngle, A_contact, ...
                     'VariableNames', {'frame','flexion_deg','A_mm2'}), rawCsv);
    fprintf('  raw per-frame CSV: %s\n', rawCsv);

    out.frame   = frameIdx;
    out.flexion = flexionAngle;
    out.area    = A_contact;
    out.name    = s.name;
end

%% =========================================================================
%% Bin contact area by flexion angle (mean / SD / count per bin)
%% =========================================================================
function [binMean, binStd, binN] = binByFlexion(flex, area, edges, flexRange)
    flex = flex(:); area = area(:);
    ok   = isfinite(flex) & isfinite(area) & ...
           flex >= flexRange(1) & flex <= flexRange(2);
    flex = flex(ok); area = area(ok);

    nB = numel(edges) - 1;
    binMean = nan(nB,1); binStd = nan(nB,1); binN = zeros(nB,1);

    idx = discretize(flex, edges);     % NaN for values outside the edges
    for b = 1:nB
        sel = (idx == b);
        if any(sel)
            binMean(b) = mean(area(sel));
            binStd(b)  = std(area(sel));
            binN(b)    = sum(sel);
        end
    end
end

%% =========================================================================
%% Read tibiofemoral flexion at given frames from a *_Native.mat
%% =========================================================================
function flex = flexionFromNative(nativeFile, frameIdx, flexCol, ...
                                  nFramesMotion, mode, zeroAtStart)
    S   = load(nativeFile);
    fn  = fieldnames(S);
    raw = S.(fn{1});                       % top-level var (expected: 'Native')

    if iscell(raw)
        M = raw{1};                        % file stores a 1x1 cell
    elseif isstruct(raw)
        sfn = fieldnames(raw); M = raw.(sfn{1});
    else
        M = raw;
    end
    M = double(M);

    assert(size(M,2) >= flexCol, ...
        'Native matrix in %s has %d columns; FLEX_COL=%d is invalid.', ...
        nativeFile, size(M,2), flexCol);

    flexFull = M(:, flexCol);
    Nmat     = numel(flexFull);
    frameIdx = frameIdx(:);

    useDirect = strcmpi(mode, 'direct');
    if useDirect && ~isempty(nFramesMotion) && nFramesMotion > 0 && nFramesMotion ~= Nmat
        warning(['Native rows (%d) ~= motion frames (%d) in %s. ' ...
                 'Switching to NORMALIZED frame mapping.'], ...
                 Nmat, nFramesMotion, nativeFile);
        useDirect = false;
    end

    if useDirect
        fi   = min(max(round(frameIdx), 1), Nmat);
        flex = flexFull(fi);
    else
        if isempty(nFramesMotion) || nFramesMotion <= 1
            nFramesMotion = max(frameIdx);
        end
        frac   = (frameIdx - 1) / max(nFramesMotion - 1, 1);
        matPos = 1 + frac * (Nmat - 1);
        flex   = interp1((1:Nmat)', flexFull, matPos, 'linear', 'extrap');
    end

    if zeroAtStart
        % Offset every frame so the MOST-EXTENDED pose reads 0 deg, i.e. the
        % flexion axis never goes below 0. One per-specimen constant is
        % subtracted from all frames.
        ref = min(flex, [], 'omitnan');
        if ~isempty(ref) && isfinite(ref)
            flex = flex - ref;
        end
    end
end

%% =========================================================================
%% Helpers (unchanged)
%% =========================================================================
function N = faceNormalsFromFV(F,V)
    v1 = V(F(:,1),:); v2 = V(F(:,2),:); v3 = V(F(:,3),:);
    N = cross(v2 - v1, v3 - v1, 2);
    nrm = sqrt(sum(N.^2,2));
    nrm(nrm==0) = 1;
    N = N ./ nrm;
end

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
        'No stylus/probe body found in %s. Bodies present: %s', ...
        fname, strjoin(fns, ', '));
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