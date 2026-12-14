x% PFcontact_perSpecimenAngleBins.m
% -------------------------------------------------------------------------
% Stage 1 of the cross-specimen heatmap pipeline.
%
% For EACH of the three specimens (MMO-09, MMO-10, MMO-11), walk through the
% motion trial frame-by-frame and accumulate per-face contact masks into
% flexion-angle bins centred on targetAngles_deg.
%
% FLEXION SOURCE (matches the contact-area pipeline exactly):
%   MMO-10, MMO-11 : 'native'        -> flexion read from <name>_Native.mat col 1
%                                       (rows match motion frames 1:1; verified).
%   MMO-09         : 'motion_calib'  -> its Native is the WRONG trial, so flexion
%                                       is recomputed from the femur-vs-tibia motion
%                                       poses and mapped onto the Native convention
%                                       with the sign/zero transform learned from
%                                       MMO-10 (a=-1, b=offset; calibration r=1.000).
%   All specimens are then offset so their most-extended pose reads 0 deg.
%
% Saves a combined .mat for Stage 2 (cross-specimen averaging).
% -------------------------------------------------------------------------

clear; clc; close all;

%% ============================ SETTINGS ==================================
projectRoot = project_root();
if isempty(projectRoot), projectRoot = pwd; end

modelDir = fullfile(projectRoot, 'model');
outDir   = fullfile(projectRoot, 'out_PFcontact', 'crossSpecimen');
if ~exist(outDir,'dir'), mkdir(outDir); end

% --- specimen list -------------------------------------------------------
% Each row: {stem, kinSubfolder, femurStl, patellaStl, maxFrame,
%            femProx, femMed, femLat, patMed, patLat, patDist, patProx,
%            motion, nativeMat, flexSource, tibMed, tibLat, tibDist}
% flexSource: 'native' or 'motion_calib'. tib* '' if not used.
specimens = {
    'MMO-09_2025_01_23_154551', '9.MMO09',  'MMO09_FemurModel_Coordinate.stl', 'MMO09_PatellaModel.stl', 201, ...
        '128','129','133','131','135','137','136','144', 'MMO-09_Native.mat', 'motion_calib','140','141','142';
    'MMO-10_2024_10_17_105748', '10.MMO10', 'MMO10_FemurModel_Coordinate.stl', 'MMO10_PatellaModel.stl', 801, ...
        '001','002','003','009','007','012','011','019', 'MMO-10_Native.mat', 'native','015','016','017';
    'MMO-11_2024_10_29_104837', '11.MMO11', 'MMO11-FemurModel.stl',            'MMO11-PatellaModel.stl', 251, ...
        '001','002','005','004','007','008','009','015', 'MMO-11_Native.mat', 'native','','','';
};
% NOTE: MMO-10 STL filenames guessed using the MMO-11 convention; adjust if needed.

% --- target flexion angles and bin half-width ----------------------------
targetAngles_deg = 0:10:40;
binHalfWidth_deg = 5;

% --- flexion options -----------------------------------------------------
FLEX_COL            = 1;          % column of Native holding TF flexion (deg)
zeroFlexionAtStart  = true;       % shift each specimen so most-extended pose = 0 deg
TIB_FLEX_AXIS       = 'x';        % rotation axis for motion-derived flexion

% --- use the whole capture (all cycles) or just up to maxFrame -----------
useFullCapture = true;
maxFrameCap    = containers.Map({'MMO-09_2025_01_23_154551'}, {3600}); % optional per-stem cap

% Where to look for the *_Native.mat files (first hit wins).
nativeSearchDirs = { ...
    fullfile(projectRoot, 'kinematics'), fullfile(projectRoot, 'native'), ...
    fullfile(projectRoot, 'data'), projectRoot };

% --- contact + misc ------------------------------------------------------
tol = 1.5;
frameStride = 1;
right_knee      = false;
stylusTipOffset = [0 0 0];

%% ===================== CALIBRATION (once, on MMO-10) ====================
% Learn motion->Native transform [a,b] from MMO-10 (has tibia landmarks AND a
% trusted Native), to apply to MMO-09.
calRow = find(strcmpi(specimens(:,1), 'MMO-10_2024_10_17_105748'), 1);
cal = struct('a',1,'b',0,'rmse',NaN,'r',NaN);
try
    cal = buildCalibration(specimens(calRow,:), projectRoot, modelDir, ...
                           nativeSearchDirs, FLEX_COL, right_knee, ...
                           stylusTipOffset, TIB_FLEX_AXIS);
    fprintf('[calibration] MMO-10: a=%+d  b=%+.2f deg  r=%.3f  RMSE=%.2f deg\n', ...
            cal.a, cal.b, cal.r, cal.rmse);
    if ~(cal.r > 0.97)
        warning('Calibration r=%.3f is low; MMO-09 flexion may be unreliable.', cal.r);
    end
catch ME
    warning('Calibration failed (%s). MMO-09 falls back to raw motion flexion.', ME.message);
end

%% ============================ MAIN LOOP =================================
nSpec = size(specimens, 1);
spec  = struct([]);

for s = 1:nSpec
    stem        = specimens{s,1};
    kinSub      = specimens{s,2};
    femurStl    = fullfile(modelDir, specimens{s,3});
    patellaStl  = fullfile(modelDir, specimens{s,4});
    maxFrame    = specimens{s,5};
    fid_femur_prox = specimens{s,6};
    fid_femur_med  = specimens{s,7};
    fid_femur_lat  = specimens{s,8};
    fid_pat_med    = specimens{s,9};
    fid_pat_lat    = specimens{s,10};
    fid_pat_dist   = specimens{s,11};
    fid_pat_prox   = specimens{s,12};
    fid_motion     = specimens{s,13};
    nativeMat      = specimens{s,14};
    flexSource     = specimens{s,15};
    fid_tib_med    = specimens{s,16};
    fid_tib_lat    = specimens{s,17};
    fid_tib_dist   = specimens{s,18};

    fprintf('\n========== SPECIMEN %d/%d : %s  (flexSource=%s) ==========\n', ...
            s, nSpec, stem, flexSource);

    % --- locate kinematics directory ---
    kinCandidates = { ...
        fullfile(projectRoot, 'data', kinSub), fullfile(projectRoot, 'data', stem), ...
        fullfile(projectRoot, 'kinematics_data', stem), ...
        fullfile(projectRoot, 'kinematics_data_v2', stem), fullfile(projectRoot, stem) };
    kinDir = '';
    for c = 1:numel(kinCandidates)
        if exist(kinCandidates{c},'dir')==7, kinDir = kinCandidates{c}; break; end
    end
    assert(~isempty(kinDir), 'No kinematics directory for %s', stem);
    fprintf('  kinDir: %s\n', kinDir);

    % --- locate Native (needed for 'native') ---
    nativeFile = locateNative(projectRoot, nativeSearchDirs, kinDir, nativeMat);
    if strcmpi(flexSource,'native')
        assert(~isempty(nativeFile), 'Native required but not found for %s.', stem);
        fprintf('  nativeMat: %s\n', nativeFile);
    end

    % --- load STLs ---
    [F_fem, V_fem] = loadStlMesh(femurStl,   'femur');
    [F_pat, V_pat] = loadStlMesh(patellaStl, 'patella');
    fprintf('  femur:   %d faces | patella: %d faces\n', size(F_fem,1), size(F_pat,1));

    % --- digitised landmarks (femur + patella) ---
    fL_med  = digitiseLandmark(kinDir, stem, fid_femur_med,  'Femur',   stylusTipOffset);
    fL_lat  = digitiseLandmark(kinDir, stem, fid_femur_lat,  'Femur',   stylusTipOffset);
    fL_prox = digitiseLandmark(kinDir, stem, fid_femur_prox, 'Femur',   stylusTipOffset);
    pL_med  = digitiseLandmark(kinDir, stem, fid_pat_med,   'Patella', stylusTipOffset);
    pL_lat  = digitiseLandmark(kinDir, stem, fid_pat_lat,   'Patella', stylusTipOffset);
    pL_dist = digitiseLandmark(kinDir, stem, fid_pat_dist,  'Patella', stylusTipOffset);
    pL_prox = digitiseLandmark(kinDir, stem, fid_pat_prox,  'Patella', stylusTipOffset);

    [trackerT_anat_fem, ~] = defineBodyFixedFrameFemur_v2( ...
        fL_med(:)', fL_lat(:)', fL_prox(:)', right_knee);
    [trackerT_anat_pat, ~] = defineBodyFixedFramePatella_4points( ...
        pL_med(:)', pL_lat(:)', pL_dist(:)', pL_prox(:)', right_knee);

    % --- load motion trial ---
    M = readRigidBodyPoses(fullfile(kinDir, sprintf('%s_%s_6d.csv', stem, fid_motion)));
    nFrames = size(M.Femur.T, 3);

    % --- choose which frames to walk ---
    if useFullCapture
        nFramesUsed = nFrames;
        if isKey(maxFrameCap, stem)
            nFramesUsed = min(nFramesUsed, maxFrameCap(stem));
            fprintf('  (capped to first %d frames)\n', nFramesUsed);
        end
    else
        nFramesUsed = min(nFrames, maxFrame);
    end
    frameIdx = 1:frameStride:nFramesUsed;
    nA = numel(frameIdx);

    % --- per-frame flexion angle (per source) -----------------------------
    switch lower(flexSource)
        case 'native'
            fN = readNativeFlex(nativeFile, FLEX_COL);
            fi = min(max(round(frameIdx(:)),1), numel(fN));
            flexPerFrame = fN(fi);
        case 'motion_calib'
            assert(isfield(M,'Tibia'), '%s: motion_calib needs a Tibia body.', stem);
            tL_med  = digitiseLandmark(kinDir, stem, fid_tib_med,  'Tibia', stylusTipOffset);
            tL_lat  = digitiseLandmark(kinDir, stem, fid_tib_lat,  'Tibia', stylusTipOffset);
            tL_dist = digitiseLandmark(kinDir, stem, fid_tib_dist, 'Tibia', stylusTipOffset);
            Ttib_anat = defineBodyFixedFrameTibia(tL_med, tL_lat, tL_dist, right_knee);
            fRaw = flexionFromMotionTF(M, trackerT_anat_fem, Ttib_anat, frameIdx(:), TIB_FLEX_AXIS);
            flexPerFrame = cal.a*fRaw + cal.b;
        otherwise
            error('Unknown flexSource: %s', flexSource);
    end
    flexPerFrame = flexPerFrame(:);
    if zeroFlexionAtStart
        ref = min(flexPerFrame, [], 'omitnan');
        if ~isempty(ref) && isfinite(ref), flexPerFrame = flexPerFrame - ref; end
    end
    fprintf('  flexion: %d frames, span %.1f .. %.1f deg\n', ...
            nA, min(flexPerFrame), max(flexPerFrame));

    % --- precompute body geometry caches ---
    femBody = buildBodyStruct(F_fem, V_fem);
    femBody.faceNormals = faceNormalsFromFV(F_fem, V_fem);
    femBody.kdtreeFaces = KDTreeSearcher(femBody.centroids);
    femBody.bbox        = [min(V_fem); max(V_fem)]';
    patBody = buildBodyStruct(F_pat, V_pat);
    patBody.faceNormals = faceNormalsFromFV(F_pat, V_pat);
    patBody.kdtreeFaces = KDTreeSearcher(patBody.centroids);
    patBody.bbox        = [min(V_pat); max(V_pat)]';

    V_pat0=V_pat; cPat0=patBody.centroids; areaPat0=patBody.areas; NormPat0=patBody.faceNormals;
    V_fem0=V_fem; cFem0=femBody.centroids; areaFem0=femBody.areas; NormFem0=femBody.faceNormals;
    nF_fem = size(F_fem,1); nF_pat = size(F_pat,1);

    % --- per-angle accumulators ---
    nBins = numel(targetAngles_deg);
    binCount_fem = zeros(nF_fem, nBins);
    binCount_pat = zeros(nF_pat, nBins);
    binFrames    = zeros(1, nBins);

    % --- frame loop ---
    tic;
    for k = 1:nA
        f       = frameIdx(k);
        flexion = flexPerFrame(k);
        if ~isfinite(flexion), continue; end
        binMask = abs(flexion - targetAngles_deg) <= binHalfWidth_deg;
        if ~any(binMask), continue; end

        Tfem_track = M.Femur.T(:,:,f); Tpat_track = M.Patella.T(:,:,f);
        if any(~isfinite(Tfem_track(:))) || any(~isfinite(Tpat_track(:))), continue; end

        wT_anatFem = Tfem_track * trackerT_anat_fem;
        wT_anatPat = Tpat_track * trackerT_anat_pat;

        femT_pat = wT_anatFem \ wT_anatPat;
        R_fp = femT_pat(1:3,1:3); t_fp = femT_pat(1:3,4)';
        Vp_in_fem=V_pat0*R_fp'+t_fp; cPat_in_fem=cPat0*R_fp'+t_fp; Npat_in_fem=NormPat0*R_fp';

        patT_fem = wT_anatPat \ wT_anatFem;
        R_pf = patT_fem(1:3,1:3); t_pf = patT_fem(1:3,4)';
        Vf_in_pat=V_fem0*R_pf'+t_pf; cFem_in_pat=cFem0*R_pf'+t_pf; Nfem_in_pat=NormFem0*R_pf';

        slaveA = struct('F',F_pat, 'V',Vp_in_fem, 'centroids',cPat_in_fem, ...
                        'areas',areaPat0, 'faceNormals',Npat_in_fem, ...
                        'bbox',[min(Vp_in_fem); max(Vp_in_fem)]');
        slaveB = struct('F',F_fem, 'V',Vf_in_pat, 'centroids',cFem_in_pat, ...
                        'areas',areaFem0, 'faceNormals',Nfem_in_pat, ...
                        'bbox',[min(Vf_in_pat); max(Vf_in_pat)]');

        try
            resA = computeContactArea_STS_hybrid_1(femBody, slaveA, tol);  % mask on patella
            resB = computeContactArea_STS_hybrid_1(patBody, slaveB, tol);  % mask on femur
            mPat = logical(resA.contactMask(:));
            mFem = logical(resB.contactMask(:));
            bins = find(binMask);
            for b = bins
                binCount_pat(:, b) = binCount_pat(:, b) + double(mPat);
                binCount_fem(:, b) = binCount_fem(:, b) + double(mFem);
                binFrames(b)       = binFrames(b) + 1;
            end
        catch ME
            warning('Frame %d failed: %s', f, ME.message);
        end

        if mod(k, max(1,round(nA/10)))==0 || k==nA
            fprintf('  frame %d/%d (flex %.1f deg, elapsed %.1fs)\n', k, nA, flexion, toc);
        end
    end

    fprintf('  Frames per bin: '); fprintf('%d ', binFrames); fprintf('\n');

    % --- store ---
    sp = struct();
    sp.stem = stem;
    sp.F_fem=F_fem; sp.V_fem=V_fem; sp.F_pat=F_pat; sp.V_pat=V_pat;
    sp.cFem_body=cFem0; sp.cPat_body=cPat0; sp.areaFem=areaFem0; sp.areaPat=areaPat0;
    sp.maxFrame=maxFrame; sp.flexSource=flexSource;
    sp.targetAngles_deg=targetAngles_deg; sp.binHalfWidth_deg=binHalfWidth_deg; sp.tol=tol;
    sp.landmarks.fL_med=fL_med; sp.landmarks.fL_lat=fL_lat; sp.landmarks.fL_prox=fL_prox;
    sp.landmarks.pL_med=pL_med; sp.landmarks.pL_lat=pL_lat;
    sp.landmarks.pL_dist=pL_dist; sp.landmarks.pL_prox=pL_prox;

    sp.bins = struct('target_deg',{},'n_frames',{},'pct_fem',{},'pct_pat',{});
    for b = 1:nBins
        sp.bins(b).target_deg = targetAngles_deg(b);
        sp.bins(b).n_frames   = binFrames(b);
        if binFrames(b) > 0
            sp.bins(b).pct_fem = 100 * binCount_fem(:,b) / binFrames(b);
            sp.bins(b).pct_pat = 100 * binCount_pat(:,b) / binFrames(b);
        else
            sp.bins(b).pct_fem = zeros(nF_fem,1);
            sp.bins(b).pct_pat = zeros(nF_pat,1);
            warning('  Bin %.1f deg has zero frames for %s', targetAngles_deg(b), stem);
        end
    end

    if isempty(spec), spec = sp; else, spec(end+1) = sp; end %#ok<SAGROW>
end

%% ============================ SAVE =====================================
stamp   = datestr(now,'yyyymmdd_HHMMSS');
matPath = fullfile(outDir, sprintf('contactBins_3specimens_%s.mat', stamp));
save(matPath, 'spec', 'targetAngles_deg', 'binHalfWidth_deg', 'tol', ...
              'frameStride', 'cal', '-v7.3');
fprintf('\nSaved combined data: %s\n', matPath);
fprintf('Hand this file to PFcontact_averageAcrossSpecimens.m\n');


%% =========================================================================
%% Calibration builder (MMO-10): learn motion->Native [a,b]
%% =========================================================================
function cal = buildCalibration(row, projectRoot, modelDir, nativeSearchDirs, ...
                                FLEX_COL, right_knee, stylusTipOffset, TIB_FLEX_AXIS) %#ok<INUSD>
    stem=row{1}; kinSub=row{2};
    fProx=row{6}; fMed=row{7}; fLat=row{8};
    fidMot=row{13}; nativeMat=row{14};
    tMed=row{16}; tLat=row{17}; tDist=row{18};

    kc = { fullfile(projectRoot,'data',kinSub), fullfile(projectRoot,'data',stem), ...
           fullfile(projectRoot,'kinematics_data',stem), ...
           fullfile(projectRoot,'kinematics_data_v2',stem), fullfile(projectRoot,stem) };
    kinDir=''; for c=1:numel(kc), if exist(kc{c},'dir')==7, kinDir=kc{c}; break; end, end
    assert(~isempty(kinDir),'Calibration: no kin dir for %s',stem);
    nativeFile = locateNative(projectRoot, nativeSearchDirs, kinDir, nativeMat);
    assert(~isempty(nativeFile),'Calibration: no Native for %s',stem);

    M = readRigidBodyPoses(fullfile(kinDir, sprintf('%s_%s_6d.csv', stem, fidMot)));
    assert(isfield(M,'Tibia'),'Calibration: no Tibia body for %s',stem);

    fL_med =digitiseLandmark(kinDir,stem,fMed, 'Femur',stylusTipOffset);
    fL_lat =digitiseLandmark(kinDir,stem,fLat, 'Femur',stylusTipOffset);
    fL_prox=digitiseLandmark(kinDir,stem,fProx,'Femur',stylusTipOffset);
    tL_med =digitiseLandmark(kinDir,stem,tMed, 'Tibia',stylusTipOffset);
    tL_lat =digitiseLandmark(kinDir,stem,tLat, 'Tibia',stylusTipOffset);
    tL_dist=digitiseLandmark(kinDir,stem,tDist,'Tibia',stylusTipOffset);
    [Tfem_anat,~]=defineBodyFixedFrameFemur_v2(fL_med(:)',fL_lat(:)',fL_prox(:)',right_knee);
    Ttib_anat=defineBodyFixedFrameTibia(tL_med,tL_lat,tL_dist,right_knee);

    nFrames=size(M.Femur.T,3);
    fM = flexionFromMotionTF(M, Tfem_anat, Ttib_anat, (1:nFrames)', TIB_FLEX_AXIS);
    fN = readNativeFlex(nativeFile, FLEX_COL);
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

%% =========================================================================
%% Tibia anatomical frame + motion flexion
%% =========================================================================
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

%% =========================================================================
%% Small utilities
%% =========================================================================
function fN = readNativeFlex(nativeFile, FLEX_COL)
    S=load(nativeFile); fn=fieldnames(S); raw=S.(fn{1});
    if iscell(raw), Mmat=raw{1}; elseif isstruct(raw), sf=fieldnames(raw); Mmat=raw.(sf{1}); else, Mmat=raw; end
    Mmat=double(Mmat);
    assert(size(Mmat,2)>=FLEX_COL,'Native has %d cols; FLEX_COL=%d invalid.',size(Mmat,2),FLEX_COL);
    fN=Mmat(:,FLEX_COL);
end

function nativeFile = locateNative(projectRoot, nativeSearchDirs, kinDir, nativeMat)
    cand = [ cellfun(@(d) fullfile(d,nativeMat), nativeSearchDirs,'uni',0), {fullfile(kinDir,nativeMat)} ];
    nativeFile='';
    for k=1:numel(cand), if exist(cand{k},'file')==2, nativeFile=cand{k}; return; end, end
end

function r = corrSafe(a,b)
    if numel(a)<3, r=NaN; return; end
    c=corrcoef(a,b); r=c(1,2);
end

function N = faceNormalsFromFV(F,V)
    v1=V(F(:,1),:); v2=V(F(:,2),:); v3=V(F(:,3),:);
    N=cross(v2-v1,v3-v1,2); nrm=sqrt(sum(N.^2,2)); nrm(nrm==0)=1; N=N./nrm;
end

function L_tracker = digitiseLandmark(kinDir, stem, fid, boneName, tipOffset)
    fname=fullfile(kinDir,sprintf('%s_%s_6d.csv',stem,fid));
    assert(exist(fname,'file')==2,'File not found: %s',fname);
    P=readRigidBodyPoses(fname); fns=fieldnames(P); stylusKey='';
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
    raw=readmatrix(csvFile,'NumHeaderLines',5); bodies=struct();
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