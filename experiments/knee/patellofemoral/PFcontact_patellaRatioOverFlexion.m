% PFcontact_patellaRatioOverFlexion.m
% -------------------------------------------------------------------------
% Plots the patella LATERAL : MEDIAL contact ratio over knee flexion at FINE
% resolution: flexion bins every 2 deg from 0 to 60 deg.
%
% The saved Stage 1 .mat only holds the six coarse bins, so this script
% re-runs the per-frame patella contact itself - mirroring exactly the loop
% in PFcontact_perSpecimenAngleBins.m (same helpers, same contact function,
% same real-flexion source) - but bins into 0:2:60 deg. It then averages the
% three specimens onto the MMO-09 reference (as in Stage 2), splits the
% reference patella into medial / lateral facets, and plots the ratio.
%
%   area_facet(b) = sum_f [ area_f * pct_f(b)/100 ]
%   ratio(b)      = lateral_area(b) / medial_area(b)
%
% The absolute mm^2 is a frequency-weighted band-area (reads high); the RATIO
% is the robust quantity.
%
% Requires the same project functions Stage 1 uses to be on the path:
%   loadStlMesh, buildBodyStruct, defineBodyFixedFrameFemur_v2,
%   defineBodyFixedFramePatella_4points, computeContactArea_STS_hybrid_1
% -------------------------------------------------------------------------

clear; clc; close all;

%% ============================ SETTINGS ==================================
projectRoot = project_root();
if isempty(projectRoot), projectRoot = pwd; end

modelDir = fullfile(projectRoot, 'model');
outDir   = fullfile(projectRoot, 'out_PFcontact', 'crossSpecimen', 'figures_medialLateral');
if ~exist(outDir,'dir'), mkdir(outDir); end

% --- specimen table (copied from PFcontact_perSpecimenAngleBins.m) -------
% {stem, kinSub, femurStl, patellaStl, maxFrame, femProx, femMed, femLat,
%  patMed, patLat, patDist, patProx, motion, nativeMat}
specimens = {
    'MMO-09_2025_01_23_154551', '9.MMO09',  'MMO09_FemurModel_Coordinate.stl', 'MMO09_PatellaModel.stl', 201, ...
        '128','129','133','131','135','137','136','144', 'MMO-09_Native.mat';
    'MMO-10_2024_10_17_105748', '10.MMO10', 'MMO10_FemurModel_Coordinate.stl', 'MMO10_PatellaModel.stl', 801, ...
        '001','002','003','009','007','012','011','019', 'MMO-10_Native.mat';
    'MMO-11_2024_10_29_104837', '11.MMO11', 'MMO11-FemurModel.stl', 'MMO11-PatellaModel.stl', 251, ...
        '001','002','005','004','007','008','009','015', 'MMO-11_Native.mat';
};

% --- FINE flexion bins ---------------------------------------------------
targetAngles_deg = 0:2:60;          % <-- 0 to 60 in 2 deg steps
binHalfWidth_deg = 1.0;             % +/- 1 deg => contiguous 2 deg windows

% --- contact / flexion settings (match Stage 1) --------------------------
tol                = 1.5;
frameStride        = 1;             % raise to speed up (e.g. 2 or 5)
right_knee         = false;
stylusTipOffset    = [0 0 0];
useFullCapture     = true;
FLEX_COL           = 1;
matFrameMode       = 'direct';
zeroFlexionAtStart = true;
nativeSearchDirs = { fullfile(projectRoot,'kinematics'), fullfile(projectRoot,'native'), ...
                     fullfile(projectRoot,'data'), projectRoot };

% --- averaging / split ---------------------------------------------------
refSpecimenIdx         = 1;         % MMO-09
applySizeNormalisation = true;
maxMatchDist_mm        = 12;
useReferenceOnly       = false;     % true = MMO-09 alone (no cross-specimen avg)
flipSides              = false;

lateralColor = [0.88 0.43 0.20];

%% ============================ PER-SPECIMEN CONTACT =====================
nSpec = size(specimens,1);
nBins = numel(targetAngles_deg);
spec  = struct([]);

for s = 1:nSpec
    stem       = specimens{s,1};  kinSub = specimens{s,2};
    femurStl   = fullfile(modelDir, specimens{s,3});
    patellaStl = fullfile(modelDir, specimens{s,4});
    fid_fem_prox=specimens{s,6}; fid_fem_med=specimens{s,7}; fid_fem_lat=specimens{s,8};
    fid_pat_med =specimens{s,9}; fid_pat_lat=specimens{s,10};
    fid_pat_dist=specimens{s,11};fid_pat_prox=specimens{s,12};
    fid_motion  =specimens{s,13};nativeMat=specimens{s,14};

    fprintf('\n===== %d/%d  %s =====\n', s, nSpec, stem);

    % locate kinematics dir
    kinCand = { fullfile(projectRoot,'data',kinSub), fullfile(projectRoot,'data',stem), ...
                fullfile(projectRoot,'kinematics_data',stem), ...
                fullfile(projectRoot,'kinematics_data_v2',stem), fullfile(projectRoot,stem) };
    kinDir='';
    for c=1:numel(kinCand), if exist(kinCand{c},'dir')==7, kinDir=kinCand{c}; break; end, end
    assert(~isempty(kinDir), 'No kinematics dir for %s', stem);

    % native flexion file
    nativeCand = [ cellfun(@(d) fullfile(d,nativeMat), nativeSearchDirs,'uni',0), {fullfile(kinDir,nativeMat)} ];
    nativeFile='';
    for c=1:numel(nativeCand), if exist(nativeCand{c},'file')==2, nativeFile=nativeCand{c}; break; end, end
    assert(~isempty(nativeFile), 'Native .mat not found for %s', stem);

    % meshes + landmarks
    [F_fem,V_fem] = loadStlMesh(femurStl,'femur');
    [F_pat,V_pat] = loadStlMesh(patellaStl,'patella');
    fL_med =digitiseLandmark(kinDir,stem,fid_fem_med ,'Femur',  stylusTipOffset);
    fL_lat =digitiseLandmark(kinDir,stem,fid_fem_lat ,'Femur',  stylusTipOffset);
    fL_prox=digitiseLandmark(kinDir,stem,fid_fem_prox,'Femur',  stylusTipOffset);
    pL_med =digitiseLandmark(kinDir,stem,fid_pat_med ,'Patella',stylusTipOffset);
    pL_lat =digitiseLandmark(kinDir,stem,fid_pat_lat ,'Patella',stylusTipOffset);
    pL_dist=digitiseLandmark(kinDir,stem,fid_pat_dist,'Patella',stylusTipOffset);
    pL_prox=digitiseLandmark(kinDir,stem,fid_pat_prox,'Patella',stylusTipOffset);

    [trackerT_anat_fem,~] = defineBodyFixedFrameFemur_v2(fL_med(:)',fL_lat(:)',fL_prox(:)',right_knee);
    [trackerT_anat_pat,~] = defineBodyFixedFramePatella_4points(pL_med(:)',pL_lat(:)',pL_dist(:)',pL_prox(:)',right_knee);

    % motion + flexion
    M = readRigidBodyPoses(fullfile(kinDir, sprintf('%s_%s_6d.csv', stem, fid_motion)));
    nFrames = size(M.Femur.T,3);
    if useFullCapture, nUsed = nFrames; else, nUsed = min(nFrames, specimens{s,5}); end
    frameIdx = 1:frameStride:nUsed;  nA = numel(frameIdx);
    flexPerFrame = flexionFromNative(nativeFile, frameIdx(:), FLEX_COL, nFrames, matFrameMode, zeroFlexionAtStart);

    % bodies (femur = master for patella mask)
    femBody = buildBodyStruct(F_fem,V_fem);
    femBody.faceNormals = faceNormalsFromFV(F_fem,V_fem);
    femBody.kdtreeFaces = KDTreeSearcher(femBody.centroids);
    femBody.bbox        = [min(V_fem); max(V_fem)]';
    patBody = buildBodyStruct(F_pat,V_pat);
    patBody.faceNormals = faceNormalsFromFV(F_pat,V_pat);
    V_pat0=V_pat; cPat0=patBody.centroids; areaPat0=patBody.areas; NormPat0=patBody.faceNormals;
    nF_pat = size(F_pat,1);

    binCount_pat = zeros(nF_pat, nBins);  binFrames = zeros(1,nBins);
    tic;
    for k = 1:nA
        f = frameIdx(k);  flexion = flexPerFrame(k);
        if ~isfinite(flexion), continue; end
        binMask = abs(flexion - targetAngles_deg) <= binHalfWidth_deg;
        if ~any(binMask), continue; end
        Tf = M.Femur.T(:,:,f);  Tp = M.Patella.T(:,:,f);
        if any(~isfinite(Tf(:))) || any(~isfinite(Tp(:))), continue; end
        wT_anatFem = Tf*trackerT_anat_fem;  wT_anatPat = Tp*trackerT_anat_pat;
        femT_pat = wT_anatFem\wT_anatPat;
        R = femT_pat(1:3,1:3); t = femT_pat(1:3,4)';
        slaveA = struct('F',F_pat,'V',V_pat0*R'+t,'centroids',cPat0*R'+t, ...
                        'areas',areaPat0,'faceNormals',NormPat0*R', ...
                        'bbox',[min(V_pat0*R'+t); max(V_pat0*R'+t)]');
        try
            resA = computeContactArea_STS_hybrid_1(femBody, slaveA, tol);
            mPat = logical(resA.contactMask(:));
            for b = find(binMask)
                binCount_pat(:,b) = binCount_pat(:,b) + double(mPat);
                binFrames(b)      = binFrames(b) + 1;
            end
        catch ME
            warning('Frame %d: %s', f, ME.message);
        end
        if mod(k,max(1,round(nA/8)))==0||k==nA, fprintf('  %d/%d (%.0fs)\n',k,nA,toc); end
    end

    sp = struct();
    sp.stem=stem; sp.F_pat=F_pat; sp.V_pat=V_pat; sp.cPat_body=cPat0;
    sp.pL_med=pL_med; sp.pL_lat=pL_lat; sp.pL_dist=pL_dist; sp.pL_prox=pL_prox;
    sp.trackerT_anat_pat = trackerT_anat_pat;
    sp.pct_pat = zeros(nF_pat, nBins);
    for b=1:nBins
        if binFrames(b)>0, sp.pct_pat(:,b)=100*binCount_pat(:,b)/binFrames(b); end
    end
    sp.binFrames = binFrames;
    if isempty(spec), spec=sp; else, spec(end+1)=sp; end %#ok<SAGROW>
end

%% ============================ AVERAGE ONTO MMO-09 ======================
F_refPat=spec(refSpecimenIdx).F_pat; V_refPat=spec(refSpecimenIdx).V_pat;
cRefPat =spec(refSpecimenIdx).cPat_body; nF_refPat=size(F_refPat,1);
bbPat_ref = max(V_refPat,[],1)-min(V_refPat,[],1);

avgPat = nan(nF_refPat, nBins);
if useReferenceOnly
    avgPat = spec(refSpecimenIdx).pct_pat;
else
    mapPat=cell(nSpec,1); distPat=cell(nSpec,1);
    for s=1:nSpec
        if s==refSpecimenIdx, mapPat{s}=(1:nF_refPat)'; distPat{s}=zeros(nF_refPat,1); continue; end
        cP = spec(s).cPat_body;
        if applySizeNormalisation
            bbPat=max(spec(s).V_pat,[],1)-min(spec(s).V_pat,[],1);
            sP=mean(bbPat_ref./max(bbPat,eps));
            cP=(cP-mean(cP,1))*sP+mean(cRefPat,1);
        end
        [iP,dP]=knnsearch(KDTreeSearcher(cP), cRefPat,'K',1);
        mapPat{s}=iP; distPat{s}=dP;
    end
    for b=1:nBins
        sm=zeros(nF_refPat,1); cn=zeros(nF_refPat,1);
        for s=1:nSpec
            if spec(s).binFrames(b)==0, continue; end
            mapped=spec(s).pct_pat(mapPat{s},b);
            ok=distPat{s}<=maxMatchDist_mm;
            sm(ok)=sm(ok)+mapped(ok); cn(ok)=cn(ok)+1;
        end
        avgPat(cn>0,b)=sm(cn>0)./cn(cn>0);
    end
end
areaPat_ref = triAreas(F_refPat,V_refPat);

%% ============================ MEDIAL / LATERAL SPLIT ===================
trkT = spec(refSpecimenIdx).trackerT_anat_pat;
pMed = toAnat(spec(refSpecimenIdx).pL_med(:)', trkT);
pLat = toAnat(spec(refSpecimenIdx).pL_lat(:)', trkT);
origin = 0.5*(pMed+pLat);  mlAxis = unitVec(pLat-pMed);
if flipSides, mlAxis=-mlAxis; end
sideProj = (cRefPat - origin)*mlAxis(:);
isLat = sideProj>0;  isMed = sideProj<=0;
fprintf('\nSplit: %d lateral, %d medial | origin-to-centroid %.1f mm\n', ...
        nnz(isLat), nnz(isMed), norm(origin-mean(V_refPat,1)));

%% ============================ RATIO PER BIN ============================
latArea=zeros(nBins,1); medArea=zeros(nBins,1);
for b=1:nBins
    frac=avgPat(:,b)/100; frac(isnan(frac))=0;
    contrib=areaPat_ref.*frac;
    latArea(b)=sum(contrib(isLat)); medArea(b)=sum(contrib(isMed));
end
ratioLM = latArea ./ max(medArea, eps);
ratioLM(latArea+medArea < eps) = NaN;   % empty bins -> gap, not zero

%% ============================ PLOT =====================================
stamp = datestr(now,'yyyymmdd_HHMMSS');
fig = figure('Color','w','Position',[100 100 950 560], ...
             'Name','Patella_LatMedRatio_vs_flexion_2deg','NumberTitle','off');
ax = axes('Parent',fig); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
plot(ax, targetAngles_deg, ratioLM, '-o', 'LineWidth', 1.8, ...
     'Color', lateralColor, 'MarkerFaceColor', lateralColor, 'MarkerSize', 5);
yline(ax, 1, '--k', 'equal (lateral = medial)', 'LineWidth', 1, 'LabelHorizontalAlignment','left');
xlabel(ax, 'Knee flexion angle (deg)', 'FontSize', 13);
ylabel(ax, 'Patella lateral : medial contact ratio', 'FontSize', 13);
title(ax, sprintf('Patella lateral/medial contact ratio over flexion (2 deg bins)  |  tol %.2f mm', tol), ...
      'FontSize', 13, 'FontWeight','bold');
set(ax,'FontSize',12); xlim(ax,[min(targetAngles_deg)-1 max(targetAngles_deg)+1]);
xticks(ax, 0:10:60);
yl = ylim(ax); ylim(ax, [0, max(1.1, yl(2))]);

outPng = fullfile(outDir, sprintf('Patella_LatMedRatio_vs_flexion_2deg_%s.png', stamp));
exportgraphics(fig, outPng, 'Resolution', 300, 'BackgroundColor','white');
fprintf('Saved: %s\n', outPng);

T = table(targetAngles_deg(:), latArea, medArea, ratioLM, ...
    'VariableNames', {'flexion_deg','lateral_area_mm2','medial_area_mm2','lat_med_ratio'});
csvPath = fullfile(outDir, sprintf('Patella_LatMedRatio_vs_flexion_2deg_%s.csv', stamp));
writetable(T, csvPath);
fprintf('Saved: %s\n\nDone.\n', csvPath);


%% =========================================================================
%% HELPER FUNCTIONS (same as Stage 1)
%% =========================================================================
function flex = flexionFromNative(nativeFile, frameIdx, flexCol, nFramesMotion, mode, zeroAtStart)
    S=load(nativeFile); fn=fieldnames(S); raw=S.(fn{1});
    if iscell(raw), Mmat=raw{1}; elseif isstruct(raw), sfn=fieldnames(raw); Mmat=raw.(sfn{1}); else, Mmat=raw; end
    Mmat=double(Mmat);
    flexFull=Mmat(:,flexCol); Nmat=numel(flexFull); frameIdx=frameIdx(:);
    useDirect=strcmpi(mode,'direct');
    if useDirect && ~isempty(nFramesMotion) && nFramesMotion>0 && nFramesMotion~=Nmat, useDirect=false; end
    if useDirect
        fi=min(max(round(frameIdx),1),Nmat); flex=flexFull(fi);
    else
        if isempty(nFramesMotion)||nFramesMotion<=1, nFramesMotion=max(frameIdx); end
        frac=(frameIdx-1)/max(nFramesMotion-1,1); matPos=1+frac*(Nmat-1);
        flex=interp1((1:Nmat)',flexFull,matPos,'linear','extrap');
    end
    if zeroAtStart, ref=min(flex,[],'omitnan'); if ~isempty(ref)&&isfinite(ref), flex=flex-ref; end, end
end

function N = faceNormalsFromFV(F,V)
    v1=V(F(:,1),:); v2=V(F(:,2),:); v3=V(F(:,3),:);
    N=cross(v2-v1,v3-v1,2); nrm=sqrt(sum(N.^2,2)); nrm(nrm==0)=1; N=N./nrm;
end

function L = digitiseLandmark(kinDir, stem, fid, boneName, tipOffset)
    fname=fullfile(kinDir, sprintf('%s_%s_6d.csv', stem, fid));
    assert(exist(fname,'file')==2,'File not found: %s',fname);
    P=readRigidBodyPoses(fname); fns=fieldnames(P); key='';
    for k=1:numel(fns)
        nm=lower(fns{k});
        if contains(nm,'stylus')||contains(nm,'shmm')||contains(nm,'probe')||contains(nm,'pointer'), key=fns{k}; break; end
    end
    assert(~isempty(key),'No stylus body in %s',fname);
    nF=size(P.(key).T,3); acc=zeros(3,1); n=0;
    for f=1:nF
        Ts=P.(key).T(:,:,f); Tb=P.(boneName).T(:,:,f);
        if any(isnan(Ts(:)))||any(isnan(Tb(:))), continue; end
        tipW=Ts*[tipOffset(:);1]; tipB=Tb\tipW; acc=acc+tipB(1:3); n=n+1;
    end
    L=acc/n;
end

function S = readRigidBodyPoses(csvFile)
    fid=fopen(csvFile,'r'); cl=onCleanup(@() fclose(fid));
    for k=1:4, fgetl(fid); end
    headers=strsplit(strtrim(fgetl(fid)),','); raw=readmatrix(csvFile,'NumHeaderLines',5);
    bodies=struct();
    for c=2:numel(headers)
        tok=headers{c};
        if endsWith(tok,' q0')
            name=strtrim(tok(1:end-3)); Q=raw(:,c:c+3); Pxyz=raw(:,c+4:c+6);
            nF=size(Q,1); T=nan(4,4,nF);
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
        if strcmpi(orig,'Femur'), S.Femur=bodies.(fns{k});
        elseif strcmpi(orig,'Patella'), S.Patella=bodies.(fns{k});
        elseif strcmpi(orig,'Tibia'), S.Tibia=bodies.(fns{k});
        else, S.(fns{k})=bodies.(fns{k}); end
    end
end

function R = quat2rotmScalarFirst(q)
    q=q(:)'; q=q/norm(q); w=q(1); x=q(2); y=q(3); z=q(4);
    R=[1-2*(y^2+z^2), 2*(x*y-z*w), 2*(x*z+y*w);
       2*(x*y+z*w), 1-2*(x^2+z^2), 2*(y*z-x*w);
       2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x^2+y^2)];
end

function A = triAreas(F,V)
    v1=V(F(:,1),:); v2=V(F(:,2),:); v3=V(F(:,3),:);
    A=0.5*sqrt(sum(cross(v2-v1,v3-v1,2).^2,2));
end

function u = unitVec(v), n=norm(v); if n==0, n=1; end, u=v/n; end

function p = toAnat(p_tracker, trackerT_anat)
    ph=trackerT_anat\[p_tracker(:);1]; p=ph(1:3)';
end