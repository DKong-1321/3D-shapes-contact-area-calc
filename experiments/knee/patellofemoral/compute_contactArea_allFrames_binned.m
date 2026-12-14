% compute_contactArea_multiSpecimen_allFrames_binned.m
% -------------------------------------------------------------------------
% Patellofemoral contact area vs knee flexion, all three specimens on one axis.
%
% FLEXION SOURCE (per specimen, resolved automatically):
%   MMO-10, MMO-11 : 'native'        -> flexion read from <name>_Native.mat col 1
%                                       (verified row==frame, r=+/-1).
%   MMO-09         : 'motion_calib'  -> Native is the WRONG trial, so flexion is
%                                       recomputed from the motion file itself
%                                       (Femur vs Tibia anatomical frames) and
%                                       mapped onto the Native convention with the
%                                       sign/zero transform learned from MMO-10.
% The MMO-10 calibration (a=-1, b=offset) is computed ONCE at startup and gave
% r=1.000 against Native, which licenses applying it to MMO-09 (same left knee,
% same digitisation order, same frame construction).
%
% Contact area is binned by flexion (binWidth) and averaged across all cycles;
% the cross-specimen mean is plotted with the three specimens.
% -------------------------------------------------------------------------

clear; clc; close all;

%% ============================ SETTINGS ==================================
projectRoot = project_root();
if isempty(projectRoot), projectRoot = pwd; end

modelDir = fullfile(projectRoot, 'model');
outDir   = fullfile(projectRoot, 'out_PFcontact');
if ~exist(outDir,'dir'), mkdir(outDir); end
stamp = datestr(now,'yyyymmdd_HHMMSS');

tol             = 1.5;
right_knee      = false;          % all three are LEFT knees
stylusTipOffset = [0 0 0];

% ----------------------- full-capture + binning options -------------------
useFullCapture  = true;
frameStep       = 1;
binWidth        = 2;
flexRange       = [-Inf Inf];
printEvery      = 100;

% ----------------------- flexion options ----------------------------------
FLEX_COL            = 1;          % Native column with TF flexion (deg)
zeroFlexionAtStart  = true;       % shift so the most-extended pose reads 0 deg
TIB_FLEX_AXIS       = 'x';        % rotation axis used to read flexion ('x' default)

% Where to look for the *_Native.mat files (first hit wins).
nativeSearchDirs = { ...
    fullfile(projectRoot, 'kinematics'), fullfile(projectRoot, 'native'), ...
    fullfile(projectRoot, 'data'), projectRoot };

% ============ POSTER FONT / LINE SETTINGS ============
posterFont.label  = 32; posterFont.tick = 28; posterFont.legend = 26;
posterFont.weight = 'bold';
posterLine.width  = 3.8; posterLine.meanWidth = 5.0; posterLine.marker = 9;
posterLegendLoc   = 'northeast';

% ----------------------- mean error band -----------------------------------
meanErrPct = 10.7;                % pooled random (instrumental) error band; [] = none

%% ============================ SPECIMENS =================================
% Each struct gains:
%   flexSource : 'native' or 'motion_calib'
%   tib_med/tib_lat/tib_dist : tibia fiducial IDs (only needed for motion_calib
%                              and for the MMO-10 calibration anchor)
specimens = { ...
    struct( ...
        'name','MMO-09', 'nativeMat','MMO-09_Native.mat', ...
        'kinSubdirs',{{ '9.MMO09','MMO-09_2025_01_23_154551' }}, ...
        'femurStl','MMO09_FemurModel_Coordinate.stl', 'patellaStl','MMO09_PatellaModel.stl', ...
        'stem','MMO-09_2025_01_23_154551', ...
        'fid_femur_prox','128','fid_femur_med','129','fid_femur_lat','133', ...
        'fid_pat_med','131','fid_pat_lat','135','fid_pat_dist','137','fid_pat_prox','136', ...
        'fid_motion','144', 'tib_med','140','tib_lat','141','tib_dist','142', ...
        'flexSource','motion_calib', 'minFrame',1, 'maxFrame',201, 'maxFrameCap',3600), ...
    struct( ...
        'name','MMO-10', 'nativeMat','MMO-10_Native.mat', ...
        'kinSubdirs',{{ '10.MMO10','MMO-10_2024_10_17_105748' }}, ...
        'femurStl','MMO10_FemurModel_Coordinate.stl', 'patellaStl','MMO10_PatellaModel.stl', ...
        'stem','MMO-10_2024_10_17_105748', ...
        'fid_femur_prox','001','fid_femur_med','002','fid_femur_lat','003', ...
        'fid_pat_med','009','fid_pat_lat','007','fid_pat_dist','012','fid_pat_prox','011', ...
        'fid_motion','019', 'tib_med','015','tib_lat','016','tib_dist','017', ...
        'flexSource','native', 'minFrame',250, 'maxFrame',801), ...
    struct( ...
        'name','MMO-11', 'nativeMat','MMO-11_Native.mat', ...
        'kinSubdirs',{{ '11.MMO11','MMO-11_2024_10_29_104837' }}, ...
        'femurStl','MMO11-FemurModel.stl', 'patellaStl','MMO11-PatellaModel.stl', ...
        'stem','MMO-11_2024_10_29_104837', ...
        'fid_femur_prox','001','fid_femur_med','002','fid_femur_lat','005', ...
        'fid_pat_med','004','fid_pat_lat','007','fid_pat_dist','008','fid_pat_prox','009', ...
        'fid_motion','015', 'tib_med','','tib_lat','','tib_dist','', ...   % tibia landmarks lost
        'flexSource','native', 'minFrame',1, 'maxFrame',251) ...
};

%% ===================== CALIBRATION (run once, on MMO-10) ================
% Learn the motion->Native transform [a,b] from the specimen flagged as the
% calibration anchor (MMO-10), so it can be applied to MMO-09.
cal = struct('a',1,'b',0,'rmse',NaN,'r',NaN);
calIdx = find(cellfun(@(s) strcmpi(s.name,'MMO-10'), specimens), 1);
if ~isempty(calIdx)
    try
        cal = buildCalibration(specimens{calIdx}, projectRoot, nativeSearchDirs, ...
                               FLEX_COL, right_knee, stylusTipOffset, TIB_FLEX_AXIS);
        fprintf('[calibration] MMO-10: a=%+d  b=%+.2f deg  r=%.3f  RMSE=%.2f deg\n', ...
                cal.a, cal.b, cal.r, cal.rmse);
        if ~(cal.r > 0.97)
            warning('Calibration r=%.3f is low; MMO-09 motion flexion may be unreliable.', cal.r);
        end
    catch ME
        warning('Calibration failed (%s). MMO-09 will fall back to raw motion flexion (a=1,b=0).', ME.message);
    end
end

%% ============================ LOOP ======================================
allFlexions = cell(numel(specimens),1);
allAreas    = cell(numel(specimens),1);
allNames    = cell(numel(specimens),1);

for sIdx = 1:numel(specimens)
    s = specimens{sIdx};
    fprintf('\n======== %s  (flexSource=%s) ========\n', s.name, s.flexSource);

    kinDir = locateKinDir(projectRoot, s);
    if isempty(kinDir), warning('No kin dir for %s.', s.name); continue; end

    nativeFile = locateNative(projectRoot, nativeSearchDirs, kinDir, s.nativeMat);
    if strcmpi(s.flexSource,'native') && isempty(nativeFile)
        warning('Native required but not found for %s.', s.name); continue;
    end

    femurStl   = fullfile(modelDir, s.femurStl);
    patellaStl = fullfile(modelDir, s.patellaStl);
    if exist(femurStl,'file')~=2 || exist(patellaStl,'file')~=2
        warning('STL missing for %s', s.name); continue;
    end

    try
        out = processSpecimen(s, kinDir, femurStl, patellaStl, nativeFile, cal, ...
                              FLEX_COL, zeroFlexionAtStart, TIB_FLEX_AXIS, ...
                              useFullCapture, frameStep, printEvery, ...
                              tol, right_knee, stylusTipOffset, outDir, stamp);
        allFlexions{sIdx} = out.flexion;
        allAreas{sIdx}    = out.area;
        allNames{sIdx}    = s.name;
    catch ME
        warning('Specimen %s failed: %s', s.name, ME.message);
        fprintf(2, '%s\n', getReport(ME,'extended','hyperlinks','off'));
    end
end

validIdx = find(~cellfun(@isempty, allAreas));
nValid   = numel(validIdx);
if nValid < 1, error('No specimens produced any data.'); end

%% ===================== COMMON FLEXION BINS ==============================
allFlat = [];
for j = 1:nValid
    fl = allFlexions{validIdx(j)}(:); ar = allAreas{validIdx(j)}(:);
    ok = isfinite(fl)&isfinite(ar); allFlat = [allFlat; fl(ok)]; %#ok<AGROW>
end
allFlat = allFlat(allFlat>=flexRange(1) & allFlat<=flexRange(2));
gLo = floor(min(allFlat)/binWidth)*binWidth;
gHi = ceil( max(allFlat)/binWidth)*binWidth;
edges   = (gLo:binWidth:gHi)';
centers = edges(1:end-1) + binWidth/2;
nB      = numel(centers);
fprintf('\nFlexion bins: %.0f to %.0f deg in %g-deg steps (%d bins).\n', gLo, gHi, binWidth, nB);

%% ===================== BIN EACH SPECIMEN ================================
binnedMean = nan(nB, numel(specimens));
binnedStd  = nan(nB, numel(specimens));
binnedN    = zeros(nB, numel(specimens));
for j = 1:nValid
    sIdx = validIdx(j);
    [m,sd,n] = binByFlexion(allFlexions{sIdx}, allAreas{sIdx}, edges, flexRange);
    binnedMean(:,sIdx)=m; binnedStd(:,sIdx)=sd; binnedN(:,sIdx)=n;
end

meanArea = mean(binnedMean(:,validIdx), 2, 'omitnan');
sdArea   = std( binnedMean(:,validIdx), 0, 2, 'omitnan');
nContrib = sum(~isnan(binnedMean(:,validIdx)), 2);

%% ============================ CSV ======================================
rows = {};
for j = 1:nValid
    sIdx = validIdx(j);
    for b = 1:nB
        if binnedN(b,sIdx) > 0
            rows(end+1,:) = {allNames{sIdx}, centers(b), binnedMean(b,sIdx), binnedStd(b,sIdx), binnedN(b,sIdx)}; %#ok<AGROW>
        end
    end
end
for b = 1:nB
    if nContrib(b) > 0
        rows(end+1,:) = {'MEAN', centers(b), meanArea(b), sdArea(b), nContrib(b)}; %#ok<AGROW>
    end
end
T = cell2table(rows, 'VariableNames', {'specimen','flexion_bin_deg','A_mean_mm2','A_sd_mm2','nFrames'});
combinedCsv = fullfile(outDir, sprintf('PFcontact_binned_tol%.2fmm_%s_allFrames.csv', tol, stamp));
writetable(T, combinedCsv);
fprintf('\nCombined binned CSV: %s\n', combinedCsv);

%% ============================ PLOT =====================================
fig = figure('Color','w','Position',[100 100 1400 800]);
hold on; grid on; box on;
colors = lines(numel(specimens)); markers = {'o','s','^'};
for sIdx = 1:numel(specimens)
    if all(isnan(binnedMean(:,sIdx))), continue; end
    plot(centers, binnedMean(:,sIdx), '-', 'Marker', markers{min(sIdx,numel(markers))}, ...
        'LineWidth', posterLine.width, 'MarkerSize', posterLine.marker, ...
        'Color', colors(sIdx,:), 'MarkerFaceColor', colors(sIdx,:), 'DisplayName', allNames{sIdx});
end
keep = nContrib > 0;
if ~isempty(meanErrPct)
    err = (meanErrPct/100)*meanArea;
    xb = [centers(keep); flipud(centers(keep))];
    yb = [meanArea(keep)-err(keep); flipud(meanArea(keep)+err(keep))];
    fill(xb, yb, [0 0 0], 'FaceAlpha',0.15, 'EdgeColor','none', ...
        'DisplayName', sprintf('\\pm%.1f%% band', meanErrPct));
end
plot(centers(keep), meanArea(keep), '-o', 'LineWidth', posterLine.meanWidth, ...
    'MarkerSize', posterLine.marker, 'Color',[0 0 0], 'MarkerFaceColor',[0 0 0], ...
    'DisplayName', sprintf('MEAN of %d specimens', nValid));

set(gca,'FontSize',posterFont.tick,'LineWidth',1.4);
xlabel('Knee flexion (deg)','FontSize',posterFont.label,'FontWeight',posterFont.weight);
ylabel('Contact area (mm^2)','FontSize',posterFont.label,'FontWeight',posterFont.weight);
xlim([floor(min(centers)/5)*5, ceil(max(centers)/5)*5]);
legend('Location',posterLegendLoc,'Interpreter','none','FontSize',posterFont.legend);
overlayPng = fullfile(outDir, sprintf('PFcontact_overlay_tol%.2fmm_%s_allFrames.png', tol, stamp));
exportgraphics(fig, overlayPng, 'Resolution', 200);
fprintf('Overlay plot: %s\n', overlayPng);


%% =========================================================================
%% Per-specimen worker
%% =========================================================================
function out = processSpecimen(s, kinDir, femurStl, patellaStl, nativeFile, cal, ...
                               FLEX_COL, zeroFlexionAtStart, TIB_FLEX_AXIS, ...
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

    [trackerT_anat_fem, ~] = defineBodyFixedFrameFemur_v2(fL_med(:)',fL_lat(:)',fL_prox(:)',right_knee);
    [trackerT_anat_pat, ~] = defineBodyFixedFramePatella_4points(pL_med(:)',pL_lat(:)',pL_dist(:)',pL_prox(:)',right_knee);

    motionCsv = fullfile(kinDir, sprintf('%s_%s_6d.csv', s.stem, s.fid_motion));
    assert(exist(motionCsv,'file')==2, 'Motion CSV not found: %s', motionCsv);
    M = readRigidBodyPoses(motionCsv);
    nFrames = size(M.Femur.T, 3);

    step = max(1, round(frameStep));
    if useFullCapture
        fEnd = nFrames;
        % optional per-specimen cap (e.g. MMO-09 stops at 3600) even in full capture
        if isfield(s,'maxFrameCap') && ~isempty(s.maxFrameCap) && isfinite(s.maxFrameCap)
            fEnd = min(nFrames, round(s.maxFrameCap));
            fprintf('  (capped to first %d frames)\n', fEnd);
        end
        frameIdx = (1:step:fEnd)';
    else
        fStart=max(1,s.minFrame); fEnd=min(nFrames,s.maxFrame);
        assert(fEnd>fStart,'%s: maxFrame<=minFrame.',s.name);
        frameIdx = (fStart:step:fEnd)';
    end
    nA = numel(frameIdx);

    % ---------- FLEXION (per specimen source) ----------
    switch lower(s.flexSource)
        case 'native'
            fN = readNativeFlex(nativeFile, FLEX_COL);
            fi = min(max(round(frameIdx),1), numel(fN));
            flexionAngle = fN(fi);
        case 'motion_calib'
            assert(isfield(M,'Tibia'), '%s: motion_calib needs a Tibia body.', s.name);
            tL_med  = digitiseLandmark(kinDir, s.stem, s.tib_med,  'Tibia', stylusTipOffset);
            tL_lat  = digitiseLandmark(kinDir, s.stem, s.tib_lat,  'Tibia', stylusTipOffset);
            tL_dist = digitiseLandmark(kinDir, s.stem, s.tib_dist, 'Tibia', stylusTipOffset);
            trackerT_anat_tib = defineBodyFixedFrameTibia(tL_med,tL_lat,tL_dist,right_knee);
            fRaw = flexionFromMotionTF(M, trackerT_anat_fem, trackerT_anat_tib, frameIdx, TIB_FLEX_AXIS);
            flexionAngle = cal.a*fRaw + cal.b;
        otherwise
            error('Unknown flexSource: %s', s.flexSource);
    end
    flexionAngle = flexionAngle(:);
    if zeroFlexionAtStart
        ref = min(flexionAngle, [], 'omitnan');
        if ~isempty(ref)&&isfinite(ref), flexionAngle = flexionAngle - ref; end
    end
    fprintf('  flexion (%s): %.1f .. %.1f deg over %d frames\n', ...
            s.flexSource, min(flexionAngle), max(flexionAngle), nA);

    % ---------- contact setup ----------
    femBody = buildBodyStruct(F_fem,V_fem);
    femBody.faceNormals = faceNormalsFromFV(F_fem,V_fem);
    femBody.kdtreeFaces = KDTreeSearcher(femBody.centroids);
    femBody.bbox = [min(V_fem); max(V_fem)]';
    patBody = buildBodyStruct(F_pat,V_pat);
    patBody.faceNormals = faceNormalsFromFV(F_pat,V_pat);
    patBody.kdtreeFaces = KDTreeSearcher(patBody.centroids);
    patBody.bbox = [min(V_pat); max(V_pat)]';

    V_pat0=V_pat; cPat0=patBody.centroids; areaPat0=patBody.areas; NormPat0=patBody.faceNormals;
    V_fem0=V_fem; cFem0=femBody.centroids; areaFem0=femBody.areas; NormFem0=femBody.faceNormals;

    A_contact = nan(nA,1); tStart=tic;
    for k = 1:nA
        f = frameIdx(k);
        Tfem_track = M.Femur.T(:,:,f); Tpat_track = M.Patella.T(:,:,f);
        if any(~isfinite(Tfem_track(:)))||any(~isfinite(Tpat_track(:))), continue; end
        wT_anatFem = Tfem_track*trackerT_anat_fem; wT_anatPat = Tpat_track*trackerT_anat_pat;

        femT_pat = wT_anatFem\wT_anatPat;
        R_fp=femT_pat(1:3,1:3); t_fp=femT_pat(1:3,4)';
        Vp_in_fem=V_pat0*R_fp'+t_fp; cPat_in_fem=cPat0*R_fp'+t_fp; Npat_in_fem=NormPat0*R_fp';
        patT_fem = wT_anatPat\wT_anatFem;
        R_pf=patT_fem(1:3,1:3); t_pf=patT_fem(1:3,4)';
        Vf_in_pat=V_fem0*R_pf'+t_pf; cFem_in_pat=cFem0*R_pf'+t_pf; Nfem_in_pat=NormFem0*R_pf';

        slaveA = struct('F',F_pat,'V',Vp_in_fem,'centroids',cPat_in_fem,'areas',areaPat0, ...
                        'faceNormals',Npat_in_fem,'bbox',[min(Vp_in_fem);max(Vp_in_fem)]');
        slaveB = struct('F',F_fem,'V',Vf_in_pat,'centroids',cFem_in_pat,'areas',areaFem0, ...
                        'faceNormals',Nfem_in_pat,'bbox',[min(Vf_in_pat);max(Vf_in_pat)]');
        try
            resA = computeContactArea_STS_hybrid(femBody, slaveA, tol);
            resB = computeContactArea_STS_hybrid(patBody, slaveB, tol);
            A_contact(k) = 0.5*(resA.contactArea + resB.contactArea);
        catch ME
            warning('Contact calc failed at frame %d: %s', f, ME.message);
        end
        if mod(k,printEvery)==0 || k==nA
            fprintf('    %5d/%5d  frame %5d  flex=%6.1f  A=%7.2f  (%.0fs)\n', ...
                k,nA,f,flexionAngle(k),A_contact(k),toc(tStart));
        end
    end

    rawCsv = fullfile(outDir, sprintf('PFcontact_%s_tol%.2fmm_%s_allFrames_raw.csv', s.name, tol, stamp));
    writetable(table(frameIdx, flexionAngle, A_contact, 'VariableNames',{'frame','flexion_deg','A_mm2'}), rawCsv);
    fprintf('  raw per-frame CSV: %s\n', rawCsv);

    out.frame=frameIdx; out.flexion=flexionAngle; out.area=A_contact; out.name=s.name;
end

%% =========================================================================
%% Calibration builder (MMO-10): learn motion->Native [a,b]
%% =========================================================================
function cal = buildCalibration(s, projectRoot, nativeSearchDirs, FLEX_COL, ...
                                right_knee, stylusTipOffset, TIB_FLEX_AXIS)
    kinDir = locateKinDir(projectRoot, s);
    assert(~isempty(kinDir), 'Calibration: no kin dir for %s', s.name);
    nativeFile = locateNative(projectRoot, nativeSearchDirs, kinDir, s.nativeMat);
    assert(~isempty(nativeFile), 'Calibration: no Native for %s', s.name);

    M = readRigidBodyPoses(fullfile(kinDir, sprintf('%s_%s_6d.csv', s.stem, s.fid_motion)));
    assert(isfield(M,'Tibia'), 'Calibration: no Tibia body for %s', s.name);

    fL_med  = digitiseLandmark(kinDir,s.stem,s.fid_femur_med, 'Femur',stylusTipOffset);
    fL_lat  = digitiseLandmark(kinDir,s.stem,s.fid_femur_lat, 'Femur',stylusTipOffset);
    fL_prox = digitiseLandmark(kinDir,s.stem,s.fid_femur_prox,'Femur',stylusTipOffset);
    tL_med  = digitiseLandmark(kinDir,s.stem,s.tib_med, 'Tibia',stylusTipOffset);
    tL_lat  = digitiseLandmark(kinDir,s.stem,s.tib_lat, 'Tibia',stylusTipOffset);
    tL_dist = digitiseLandmark(kinDir,s.stem,s.tib_dist,'Tibia',stylusTipOffset);
    [Tfem_anat,~] = defineBodyFixedFrameFemur_v2(fL_med(:)',fL_lat(:)',fL_prox(:)',right_knee);
    Ttib_anat     = defineBodyFixedFrameTibia(tL_med,tL_lat,tL_dist,right_knee);

    nFrames = size(M.Femur.T,3);
    fM = flexionFromMotionTF(M, Tfem_anat, Ttib_anat, (1:nFrames)', TIB_FLEX_AXIS);
    fN = readNativeFlex(nativeFile, FLEX_COL);
    nC = min(numel(fM),numel(fN)); fM=fM(1:nC); fN=fN(1:nC);
    ok = isfinite(fM)&isfinite(fN); fM=fM(ok); fN=fN(ok);
    assert(numel(fM)>10,'Calibration: too few overlapping finite frames.');

    best = struct('a',1,'b',0,'rmse',inf,'r',0);
    for a = [1 -1]
        b = mean(fN - a*fM);
        pred = a*fM + b;
        rmse = sqrt(mean((fN-pred).^2));
        r = corrSafe(fN,pred);
        if rmse < best.rmse, best = struct('a',a,'b',b,'rmse',rmse,'r',r); end
    end
    cal = best;
end

%% =========================================================================
%% Tibia anatomical frame + motion flexion
%% =========================================================================
function trackerT_anat_tib = defineBodyFixedFrameTibia(tL_med, tL_lat, tL_dist, right_knee)
    tL_med=tL_med(:)'; tL_lat=tL_lat(:)'; tL_dist=tL_dist(:)';
    e1 = tL_lat - tL_med; e1 = e1/norm(e1);
    midML = 0.5*(tL_med + tL_lat);
    up = midML - tL_dist; up = up/norm(up);
    e2 = up - (up*e1')*e1; e2 = e2/norm(e2);
    e3 = cross(e1,e2); e3 = e3/norm(e3);
    e1 = cross(e2,e3); e1 = e1/norm(e1);
    if right_knee, e1=-e1; e3=-e3; end
    trackerT_anat_tib = eye(4);
    trackerT_anat_tib(1:3,1:3) = [e1(:),e2(:),e3(:)];
    trackerT_anat_tib(1:3,4)   = midML(:);
end

function flexRaw = flexionFromMotionTF(M, Tfem_anat, Ttib_anat, frameIdx, axisChar)
    if nargin<5, axisChar='x'; end
    frameIdx=frameIdx(:); n=numel(frameIdx); flexRaw=nan(n,1);
    for k=1:n
        f=frameIdx(k);
        Tf=M.Femur.T(:,:,f); Tt=M.Tibia.T(:,:,f);
        if any(~isfinite(Tf(:)))||any(~isfinite(Tt(:))), continue; end
        wFem=Tf*Tfem_anat; wTib=Tt*Ttib_anat;
        tibT_fem = wTib\wFem; R=tibT_fem(1:3,1:3);
        switch lower(axisChar)
            case 'x', flexRaw(k)=atan2d(R(3,2),R(3,3));
            case 'y', flexRaw(k)=atan2d(R(1,3),R(1,1));
            case 'z', flexRaw(k)=atan2d(R(2,1),R(1,1));
            otherwise, flexRaw(k)=atan2d(R(3,2),R(3,3));
        end
    end
end

%% =========================================================================
%% Binning + small utilities
%% =========================================================================
function [binMean,binStd,binN] = binByFlexion(flex, area, edges, flexRange)
    flex=flex(:); area=area(:);
    ok = isfinite(flex)&isfinite(area)&flex>=flexRange(1)&flex<=flexRange(2);
    flex=flex(ok); area=area(ok);
    nB=numel(edges)-1; binMean=nan(nB,1); binStd=nan(nB,1); binN=zeros(nB,1);
    idx=discretize(flex,edges);
    for b=1:nB
        sel=(idx==b);
        if any(sel), binMean(b)=mean(area(sel)); binStd(b)=std(area(sel)); binN(b)=sum(sel); end
    end
end

function fN = readNativeFlex(nativeFile, FLEX_COL)
    S=load(nativeFile); fn=fieldnames(S); raw=S.(fn{1});
    if iscell(raw), Mmat=raw{1}; elseif isstruct(raw), sf=fieldnames(raw); Mmat=raw.(sf{1}); else, Mmat=raw; end
    Mmat=double(Mmat);
    assert(size(Mmat,2)>=FLEX_COL,'Native has %d cols; FLEX_COL=%d invalid.',size(Mmat,2),FLEX_COL);
    fN=Mmat(:,FLEX_COL);
end

function r = corrSafe(a,b)
    if numel(a)<3, r=NaN; return; end
    c=corrcoef(a,b); r=c(1,2);
end

function kinDir = locateKinDir(projectRoot, s)
    cand = {};
    for kk=1:numel(s.kinSubdirs), cand{end+1}=fullfile(projectRoot,'data',s.kinSubdirs{kk}); end %#ok<AGROW>
    cand{end+1}=fullfile(projectRoot,'kinematics_data',s.stem);
    cand{end+1}=fullfile(projectRoot,'kinematics_data_v2',s.stem);
    cand{end+1}=fullfile(projectRoot,s.stem);
    kinDir='';
    for k=1:numel(cand), if exist(cand{k},'dir')==7, kinDir=cand{k}; return; end, end
end

function nativeFile = locateNative(projectRoot, nativeSearchDirs, kinDir, nativeMat)
    cand = [ cellfun(@(d) fullfile(d,nativeMat), nativeSearchDirs,'uni',0), {fullfile(kinDir,nativeMat)} ];
    nativeFile='';
    for k=1:numel(cand), if exist(cand{k},'file')==2, nativeFile=cand{k}; return; end, end
end

function N = faceNormalsFromFV(F,V)
    v1=V(F(:,1),:); v2=V(F(:,2),:); v3=V(F(:,3),:);
    N=cross(v2-v1,v3-v1,2); nrm=sqrt(sum(N.^2,2)); nrm(nrm==0)=1; N=N./nrm;
end

function L_tracker = digitiseLandmark(kinDir, stem, fid, boneName, tipOffset)
    fname = fullfile(kinDir, sprintf('%s_%s_6d.csv', stem, fid));
    assert(exist(fname,'file')==2, 'File not found: %s', fname);
    P = readRigidBodyPoses(fname);
    fns = fieldnames(P); stylusKey='';
    for k=1:numel(fns)
        nm=lower(fns{k});
        if contains(nm,'stylus')||contains(nm,'shmm')||contains(nm,'probe')||contains(nm,'pointer')
            stylusKey=fns{k}; break;
        end
    end
    assert(~isempty(stylusKey),'No stylus/probe body in %s',fname);
    nF=size(P.(stylusKey).T,3); L_acc=zeros(3,1); n=0;
    for f=1:nF
        Ts=P.(stylusKey).T(:,:,f); Tb=P.(boneName).T(:,:,f);
        if any(isnan(Ts(:)))||any(isnan(Tb(:))), continue; end
        tipW=Ts*[tipOffset(:);1]; tipB=Tb\tipW; L_acc=L_acc+tipB(1:3); n=n+1;
    end
    L_tracker=L_acc/n;
end

function S = readRigidBodyPoses(csvFile)
    fid=fopen(csvFile,'r'); cleaner=onCleanup(@() fclose(fid));
    for k=1:4, fgetl(fid); end
    headerLine=fgetl(fid); headers=strsplit(strtrim(headerLine),',');
    raw=readmatrix(csvFile,'NumHeaderLines',5);
    bodies=struct();
    for c=2:numel(headers)
        tok=headers{c};
        if endsWith(tok,' q0')
            name=strtrim(tok(1:end-3));
            Q=raw(:,c:c+3); Pxyz=raw(:,c+4:c+6); nF=size(Q,1); T=nan(4,4,nF);
            for f=1:nF
                if any(isnan(Q(f,:)))||any(isnan(Pxyz(f,:))), continue; end
                R=quat2rotmScalarFirst(Q(f,:)); Th=eye(4); Th(1:3,1:3)=R; Th(1:3,4)=Pxyz(f,:)'; T(:,:,f)=Th;
            end
            bodies.(matlab.lang.makeValidName(name)).T=T;
            bodies.(matlab.lang.makeValidName(name)).originalName=name;
        end
    end
    fns=fieldnames(bodies); S=struct();
    for k=1:numel(fns)
        orig=bodies.(fns{k}).originalName;
        if     strcmpi(orig,'Femur'),   S.Femur=bodies.(fns{k});
        elseif strcmpi(orig,'Patella'), S.Patella=bodies.(fns{k});
        elseif strcmpi(orig,'Tibia'),   S.Tibia=bodies.(fns{k});
        else,                           S.(fns{k})=bodies.(fns{k});
        end
    end
end

function R = quat2rotmScalarFirst(q)
    q=q(:)'; q=q/norm(q); w=q(1); x=q(2); y=q(3); z=q(4);
    R=[1-2*(y^2+z^2), 2*(x*y-z*w), 2*(x*z+y*w);
       2*(x*y+z*w), 1-2*(x^2+z^2), 2*(y*z-x*w);
       2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x^2+y^2)];
end