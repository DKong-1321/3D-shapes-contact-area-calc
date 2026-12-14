% check_MMO09_flexion.m   (SELF-CONTAINED)
% -------------------------------------------------------------------------
% Independent sanity check on the MMO-09 motion-derived TF flexion (and a
% bonus confirmation for MMO-10/11). It does NOT need a trusted second
% flexion source - which is the whole point, since MMO-09's Native is the
% wrong trial. Instead it uses the PATELLA (a different bone) as an
% independent signal.
%
% For each specimen it computes, on the motion clock, frame by frame:
%   * TF flexion  = femur relative to TIBIA  (about tibial ML axis)
%   * PF flexion  = patella relative to FEMUR (about femoral ML axis)
% TF and PF flexion are biomechanically coupled (the patella tracks the
% trochlea as the knee bends), so if the tibial frame is producing a real
% flexion signal, TF and PF must rise and fall together -> high correlation.
%
% It reports, per specimen:
%   - corr(TF, PF)                      : signal validity (independent bone)
%   - cycle count + peak/min            : shape/range plausibility
%   - monotonic-fraction on up-ramps    : internal consistency of the axis
% and draws overlays.
%
% WHAT IT CAN AND CANNOT DO (read this):
%   CAN  : confirm the flexion signal is real, correctly shaped, not the
%          'wrong trial / dead axis' failure that broke MMO-09 before.
%   CANNOT: independently pin the absolute SIGN and ZERO of MMO-09 - those
%          still rely on the MMO-10 calibration transferring (same side,
%          same digitisation order). This is a robustness check, not a
%          second calibration.
%
% Only external dependency: defineBodyFixedFrameFemur_v2 and
% defineBodyFixedFramePatella_4points (already on your path).
% -------------------------------------------------------------------------

clear; clc; close all;

%% ---------------------------------------------------------------- settings
projectRoot = project_root();
if isempty(projectRoot), projectRoot = pwd; end
right_knee = false; stylusTipOffset = [0 0 0];

% {name, stem, kinSub, motionFid,
%  femProx, femMed, femLat,  patMed, patLat, patDist, patProx,
%  tibMed, tibLat, tibDist}    (tib '' if lost)
S = {
 'MMO-09','MMO-09_2025_01_23_154551','9.MMO09', '144', ...
     '128','129','133', '131','135','137','136', '140','141','142';
 'MMO-10','MMO-10_2024_10_17_105748','10.MMO10','019', ...
     '001','002','003', '009','007','012','011', '015','016','017';
 'MMO-11','MMO-11_2024_10_29_104837','11.MMO11','015', ...
     '001','002','005', '004','007','008','009', '',   '',   '';
};

nSpec = size(S,1);
figure('Color','w','Position',[60 60 1300 880]);

for i = 1:nSpec
    name=S{i,1}; stem=S{i,2}; kinSub=S{i,3}; fidMot=S{i,4};
    fProx=S{i,5}; fMed=S{i,6}; fLat=S{i,7};
    pMed=S{i,8}; pLat=S{i,9}; pDist=S{i,10}; pProx=S{i,11};
    tMed=S{i,12}; tLat=S{i,13}; tDist=S{i,14};
    haveTibia = ~isempty(tMed);

    fprintf('\n===== %s =====\n', name);

    % locate kin dir
    kc = { fullfile(projectRoot,'data',kinSub), fullfile(projectRoot,'data',stem), ...
           fullfile(projectRoot,'kinematics_data',stem), ...
           fullfile(projectRoot,'kinematics_data_v2',stem), fullfile(projectRoot,stem) };
    kinDir=''; for c=1:numel(kc), if exist(kc{c},'dir')==7, kinDir=kc{c}; break; end, end
    if isempty(kinDir), warning('  no kin dir for %s', name); continue; end

    M = readRigidBodyPoses(fullfile(kinDir, sprintf('%s_%s_6d.csv', stem, fidMot)));
    nFrames = size(M.Femur.T,3);

    % femur + patella anatomical frames
    fL_med  = digitiseLandmark(kinDir,stem,fMed, 'Femur',  stylusTipOffset);
    fL_lat  = digitiseLandmark(kinDir,stem,fLat, 'Femur',  stylusTipOffset);
    fL_prox = digitiseLandmark(kinDir,stem,fProx,'Femur',  stylusTipOffset);
    pL_med  = digitiseLandmark(kinDir,stem,pMed, 'Patella',stylusTipOffset);
    pL_lat  = digitiseLandmark(kinDir,stem,pLat, 'Patella',stylusTipOffset);
    pL_dist = digitiseLandmark(kinDir,stem,pDist,'Patella',stylusTipOffset);
    pL_prox = digitiseLandmark(kinDir,stem,pProx,'Patella',stylusTipOffset);
    [Tfem_anat,~] = defineBodyFixedFrameFemur_v2(fL_med(:)',fL_lat(:)',fL_prox(:)',right_knee);
    [Tpat_anat,~] = defineBodyFixedFramePatella_4points(pL_med(:)',pL_lat(:)',pL_dist(:)',pL_prox(:)',right_knee);

    % PF flexion: patella relative to femur, about femoral ML axis (X)
    pfFlex = nan(nFrames,1);
    for f=1:nFrames
        Tf=M.Femur.T(:,:,f); Tp=M.Patella.T(:,:,f);
        if any(~isfinite(Tf(:)))||any(~isfinite(Tp(:))), continue; end
        wFem=Tf*Tfem_anat; wPat=Tp*Tpat_anat;
        femT_pat = wFem\wPat; R=femT_pat(1:3,1:3);
        pfFlex(f) = atan2d(R(3,2),R(3,3));
    end

    % TF flexion: femur relative to tibia (if tibia landmarks available)
    tfFlex = nan(nFrames,1);
    if haveTibia && isfield(M,'Tibia')
        tL_med  = digitiseLandmark(kinDir,stem,tMed, 'Tibia',stylusTipOffset);
        tL_lat  = digitiseLandmark(kinDir,stem,tLat, 'Tibia',stylusTipOffset);
        tL_dist = digitiseLandmark(kinDir,stem,tDist,'Tibia',stylusTipOffset);
        Ttib_anat = defineBodyFixedFrameTibia(tL_med,tL_lat,tL_dist,right_knee);
        for f=1:nFrames
            Tf=M.Femur.T(:,:,f); Tt=M.Tibia.T(:,:,f);
            if any(~isfinite(Tf(:)))||any(~isfinite(Tt(:))), continue; end
            wFem=Tf*Tfem_anat; wTib=Tt*Ttib_anat;
            tibT_fem = wTib\wFem; R=tibT_fem(1:3,1:3);
            tfFlex(f) = atan2d(R(3,2),R(3,3));
        end
    end

    % ---- metrics ----
    pfZ = pfFlex - min(pfFlex,[],'omitnan');
    if haveTibia
        % align TF sign to PF for display (corr sign tells us the relationship)
        ok = isfinite(tfFlex)&isfinite(pfFlex);
        rTFPF = corrLocal(tfFlex(ok), pfFlex(ok));
        tfDisp = sign(rTFPF)*tfFlex;          % flip for overlay if anti-correlated
        tfDispZ = tfDisp - min(tfDisp,[],'omitnan');
        nCyc = countCycles(tfFlex);
        monoFrac = upRampMonotonicFraction(tfFlex);
        fprintf('  corr(TF, PF) = %+.3f   |corr| = %.3f\n', rTFPF, abs(rTFPF));
        fprintf('  TF flexion span: %.1f .. %.1f deg   (~%d cycles)\n', ...
                min(tfFlex), max(tfFlex), nCyc);
        fprintf('  up-ramp monotonic fraction: %.2f  (1.0 = perfectly increasing)\n', monoFrac);
        if abs(rTFPF) > 0.9
            fprintf('  --> PASS: TF tracks PF strongly -> tibial-frame flexion is a real signal.\n');
        elseif abs(rTFPF) > 0.75
            fprintf('  --> MARGINAL: TF and PF only loosely coupled; inspect the overlay.\n');
        else
            fprintf('  --> FAIL: TF does not track PF -> tibial frame / axis is suspect.\n');
        end
    else
        rTFPF = NaN; tfDispZ = [];
        fprintf('  (tibia landmarks lost -> TF-from-motion not available; PF shown for reference)\n');
        nCyc = countCycles(pfFlex);
        fprintf('  PF flexion span: %.1f .. %.1f deg   (~%d cycles)\n', ...
                min(pfFlex), max(pfFlex), nCyc);
    end

    % ---- plots ----
    subplot(nSpec,2,2*i-1); hold on; grid on; box on;
    plot(pfZ,'b-','DisplayName','PF flexion (patella vs femur)');
    if haveTibia, plot(tfDispZ,'r-','DisplayName','TF flexion (femur vs tibia)'); end
    xlabel('frame'); ylabel('flexion (deg, zeroed)');
    if haveTibia
        title(sprintf('%s  TF vs PF overlay   |r|=%.3f', name, abs(rTFPF)),'Interpreter','none');
    else
        title(sprintf('%s  PF only (tibia lost)', name),'Interpreter','none');
    end
    if i==1, legend('Location','best'); end

    subplot(nSpec,2,2*i); hold on; grid on; box on;
    if haveTibia
        ok = isfinite(tfFlex)&isfinite(pfFlex);
        plot(pfFlex(ok), tfFlex(ok), 'k.','MarkerSize',3);
        xlabel('PF flexion (deg)'); ylabel('TF flexion (deg)');
        title('TF vs PF scatter (tight line = coupled)');
    else
        plot(pfFlex,'b-'); xlabel('frame'); ylabel('PF flexion (deg)');
        title('PF flexion trace');
    end
end

sgtitle('MMO-09/10/11 flexion sanity check (TF tracked against independent PF signal)','FontWeight','bold');
fprintf('\nKey result is MMO-09 corr(TF,PF): high |r| = the repaired flexion is a real,\n');
fprintf('correctly shaped signal. Absolute sign/zero still rely on the MMO-10 calibration.\n');


%% ========================= local functions =============================
function trackerT_anat_tib = defineBodyFixedFrameTibia(tL_med,tL_lat,tL_dist,right_knee)
    tL_med=tL_med(:)'; tL_lat=tL_lat(:)'; tL_dist=tL_dist(:)';
    e1=tL_lat-tL_med; e1=e1/norm(e1);
    midML=0.5*(tL_med+tL_lat); up=midML-tL_dist; up=up/norm(up);
    e2=up-(up*e1')*e1; e2=e2/norm(e2);
    e3=cross(e1,e2); e3=e3/norm(e3);
    e1=cross(e2,e3); e1=e1/norm(e1);
    if right_knee, e1=-e1; e3=-e3; end
    trackerT_anat_tib=eye(4);
    trackerT_anat_tib(1:3,1:3)=[e1(:),e2(:),e3(:)];
    trackerT_anat_tib(1:3,4)=midML(:);
end

function n = countCycles(x)
% rough cycle count: number of times the signal crosses its mid-level upward
    x=x(isfinite(x)); if numel(x)<10, n=0; return; end
    mid = 0.5*(max(x)+min(x));
    up = x(1:end-1) < mid & x(2:end) >= mid;
    n = sum(up);
end

function frac = upRampMonotonicFraction(x)
% fraction of frames on rising sections where flexion is non-decreasing
    x=x(:); d=diff(x); d=d(isfinite(d));
    rising = d > 0.02;            % rising-ish
    if ~any(rising), frac=NaN; return; end
    % within rising regions, fraction that are actually >0 (monotone up)
    frac = sum(d(rising)>0)/sum(rising);
end

function r = corrLocal(a,b)
    if numel(a)<3, r=NaN; return; end
    c=corrcoef(a,b); r=c(1,2);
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