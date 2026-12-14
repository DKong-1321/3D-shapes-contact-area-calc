% check_NativeMotionAlignment.m
% -------------------------------------------------------------------------
% DIAGNOSTIC ONLY - changes nothing in your pipeline. For each specimen it
% answers one question: how does the *_Native.mat file line up with the
% motion _6d.csv file?  The two share a physical signal - patellofemoral
% (PF) flexion - so we can compare them directly:
%
%   * Native PF flexion  = column 7 of the Native matrix   (PF_COL below)
%   * Motion PF flexion  = recomputed from the Femur & Patella poses in the
%                          _6d.csv, using the SAME anatomical frames as the
%                          contact pipeline, then taking the flexion angle.
%
% It plots three things per specimen and prints a verdict:
%   (1) row==frame (direct)         -> Native row i vs motion frame i
%   (2) normalized (fraction)       -> both stretched to [0,1]
% Whichever overlay makes the PF-flexion cycles coincide is the correct map.
%
%   - If the DIRECT overlay matches for the first 2732-ish frames and then
%     the motion trace simply continues -> the Native is a TRIMMED/!shorter
%     recording at the SAME rate  -> truncating to nRows (your idea) is right.
%   - If the NORMALIZED overlay matches across the whole trial -> the Native
%     is the SAME window at a LOWER sample rate -> keep normalized mapping.
%
% Edit projectRoot below if this script is not sitting in the project root.
% -------------------------------------------------------------------------

clear; clc; close all;

%% ---------------------------------------------------------------- settings
projectRoot = project_root();
if isempty(projectRoot), projectRoot = pwd; end

PF_COL          = 7;      % Native column holding PF flexion (deg)
right_knee      = false;
stylusTipOffset = [0 0 0];

nativeSearchDirs = { ...
    fullfile(projectRoot,'kinematics'), fullfile(projectRoot,'native'), ...
    fullfile(projectRoot,'data'), projectRoot };

% {stem, kinSubfolder, motionFid, patMed, patLat, patDist, patProx,
%  femurProx, femurMed, femurLat, nativeMat}
specimens = {
 'MMO-09_2025_01_23_154551','9.MMO09', '144','131','135','137','136','128','129','133','MMO-09_Native.mat';
 'MMO-10_2024_10_17_105748','10.MMO10','019','009','007','012','011','001','002','003','MMO-10_Native.mat';
 'MMO-11_2024_10_29_104837','11.MMO11','015','004','007','008','009','001','002','005','MMO-11_Native.mat';
};

%% ---------------------------------------------------------------- loop
nSpec = size(specimens,1);
figure('Color','w','Position',[80 80 1300 850]);

for s = 1:nSpec
    stem   = specimens{s,1}; kinSub = specimens{s,2}; fidMot = specimens{s,3};
    pMed=specimens{s,4}; pLat=specimens{s,5}; pDist=specimens{s,6}; pProx=specimens{s,7};
    fProx=specimens{s,8}; fMed=specimens{s,9}; fLat=specimens{s,10};
    nativeMat=specimens{s,11};

    fprintf('\n===== %s =====\n', stem);

    % --- locate kinematics dir ---
    kinCand = { fullfile(projectRoot,'data',kinSub), fullfile(projectRoot,'data',stem), ...
                fullfile(projectRoot,'kinematics_data',stem), ...
                fullfile(projectRoot,'kinematics_data_v2',stem), fullfile(projectRoot,stem) };
    kinDir=''; for c=1:numel(kinCand), if exist(kinCand{c},'dir')==7, kinDir=kinCand{c}; break; end, end
    assert(~isempty(kinDir),'No kin dir for %s',stem);

    % --- locate native ---
    natCand = [ cellfun(@(d) fullfile(d,nativeMat), nativeSearchDirs,'uni',0), {fullfile(kinDir,nativeMat)} ];
    nativeFile=''; for c=1:numel(natCand), if exist(natCand{c},'file')==2, nativeFile=natCand{c}; break; end, end
    assert(~isempty(nativeFile),'No native for %s',stem);

    % --- Native PF flexion ---
    nat = load(nativeFile); fn=fieldnames(nat); raw=nat.(fn{1});
    if iscell(raw), Mmat=raw{1}; elseif isstruct(raw), sf=fieldnames(raw); Mmat=raw.(sf{1}); else, Mmat=raw; end
    Mmat=double(Mmat);
    pfNative = Mmat(:,PF_COL);
    nRows = numel(pfNative);

    % --- motion poses ---
    M = readRigidBodyPoses(fullfile(kinDir, sprintf('%s_%s_6d.csv', stem, fidMot)));
    nFrames = size(M.Femur.T,3);
    haveTibia = isfield(M,'Tibia');
    fprintf('  Native rows = %d   motion frames = %d   ratio = %.3f   Tibia present: %d\n', ...
            nRows, nFrames, nFrames/nRows, haveTibia);

    % --- anatomical frames (same as contact pipeline) ---
    fL_med  = digitiseLandmark(kinDir, stem, fMed,  'Femur',   stylusTipOffset);
    fL_lat  = digitiseLandmark(kinDir, stem, fLat,  'Femur',   stylusTipOffset);
    fL_prox = digitiseLandmark(kinDir, stem, fProx, 'Femur',   stylusTipOffset);
    pL_med  = digitiseLandmark(kinDir, stem, pMed,  'Patella', stylusTipOffset);
    pL_lat  = digitiseLandmark(kinDir, stem, pLat,  'Patella', stylusTipOffset);
    pL_dist = digitiseLandmark(kinDir, stem, pDist, 'Patella', stylusTipOffset);
    pL_prox = digitiseLandmark(kinDir, stem, pProx, 'Patella', stylusTipOffset);
    [trackerT_anat_fem,~] = defineBodyFixedFrameFemur_v2(fL_med(:)',fL_lat(:)',fL_prox(:)',right_knee);
    [trackerT_anat_pat,~] = defineBodyFixedFramePatella_4points(pL_med(:)',pL_lat(:)',pL_dist(:)',pL_prox(:)',right_knee);

    % --- motion PF flexion per frame (flexion = X-axis rotation of pat-in-fem) ---
    pfMotion = nan(nFrames,1);
    for f = 1:nFrames
        Tf = M.Femur.T(:,:,f); Tp = M.Patella.T(:,:,f);
        if any(~isfinite(Tf(:))) || any(~isfinite(Tp(:))), continue; end
        wFem = Tf*trackerT_anat_fem; wPat = Tp*trackerT_anat_pat;
        femT_pat = wFem\wPat;
        pfMotion(f) = flexionFromR(femT_pat(1:3,1:3));
    end

    % zero both to their own minimum so offsets don't confuse the eye
    pfNativeZ = pfNative - min(pfNative,[],'omitnan');
    pfMotionZ = pfMotion - min(pfMotion,[],'omitnan');

    % ---- (1) DIRECT overlay: row i vs frame i ----
    subplot(nSpec,2,2*s-1); hold on; grid on; box on;
    plot((1:nFrames), pfMotionZ, 'b-', 'LineWidth',1.0, 'DisplayName','motion PF (frame)');
    plot((1:nRows),  pfNativeZ, 'r-', 'LineWidth',1.0, 'DisplayName','Native PF (row)');
    xline(nRows,'k--','HandleVisibility','off');
    title(sprintf('%s  DIRECT (row==frame)', stem),'Interpreter','none');
    xlabel('index'); ylabel('PF flexion (deg, zeroed)');
    if s==1, legend('Location','best'); end

    % ---- (2) NORMALIZED overlay: both stretched to [0,1] ----
    subplot(nSpec,2,2*s); hold on; grid on; box on;
    xnN = ((1:nRows)'  -1)/max(nRows-1,1);
    xnM = ((1:nFrames)'-1)/max(nFrames-1,1);
    plot(xnM, pfMotionZ, 'b-', 'LineWidth',1.0, 'DisplayName','motion PF');
    plot(xnN, pfNativeZ, 'r-', 'LineWidth',1.0, 'DisplayName','Native PF');
    title(sprintf('%s  NORMALIZED (fraction of trial)', stem),'Interpreter','none');
    xlabel('fraction through trial'); ylabel('PF flexion (deg, zeroed)');

    % ---- numeric verdict ----
    % correlation under DIRECT (first min(nRows,nFrames) samples)
    nC = min(nRows,nFrames);
    a = pfNativeZ(1:nC); b = pfMotionZ(1:nC);
    ok = isfinite(a)&isfinite(b);
    rDirect = corrSafe(a(ok), b(ok));
    % correlation under NORMALIZED (resample Native onto motion grid)
    pfNatOnMot = interp1((1:nRows)', pfNative, 1+xnM*(nRows-1), 'linear','extrap');
    pfNatOnMotZ = pfNatOnMot - min(pfNatOnMot,[],'omitnan');
    ok2 = isfinite(pfNatOnMotZ)&isfinite(pfMotionZ);
    rNorm = corrSafe(pfNatOnMotZ(ok2), pfMotionZ(ok2));

    fprintf('  PF-flexion correlation:  DIRECT r = %.3f   NORMALIZED r = %.3f\n', rDirect, rNorm);
    if rDirect > 0.97 && rDirect >= rNorm
        fprintf('  VERDICT: DIRECT fits best -> same rate; Native is a TRIMMED/shorter trial.\n');
        fprintf('           => truncating motion to the first %d frames (row==frame) is correct.\n', nRows);
    elseif rNorm > 0.97 && rNorm > rDirect
        fprintf('  VERDICT: NORMALIZED fits best -> same window, lower sample rate.\n');
        fprintf('           => keep the normalized (fraction-of-trial) mapping.\n');
    else
        fprintf(['  VERDICT: NEITHER mapping is clean (best r = %.3f). The files may be\n' ...
                 '           different trials or have lead-in/lead-out offsets; inspect the\n' ...
                 '           plots and consider anchoring on matched start/end frames.\n'], max(rDirect,rNorm));
    end
end

sgtitle('Native vs motion PF-flexion alignment check', 'FontWeight','bold');
fprintf('\nDone. Read the verdicts above and compare the left (direct) vs right (normalized) columns.\n');


%% ---------------------------------------------------------------- helpers
function ang = flexionFromR(R)
% Flexion taken as rotation about the body X-axis (matches a standard
% Grood-Suntay-style flex/ext as the first rotation). If your pipeline
% defines flexion about a different axis, the cycle SHAPE still matches,
% which is all this diagnostic needs.
    ang = atan2d(R(3,2), R(3,3));
end

function r = corrSafe(a,b)
    if numel(a) < 3, r = NaN; return; end
    c = corrcoef(a,b); r = c(1,2);
end

function L_tracker = digitiseLandmark(kinDir, stem, fid, boneName, tipOffset)
    fname = fullfile(kinDir, sprintf('%s_%s_6d.csv', stem, fid));
    assert(exist(fname,'file')==2, 'File not found: %s', fname);
    P = readRigidBodyPoses(fname);
    fns = fieldnames(P); stylusKey = '';
    for k = 1:numel(fns)
        nm = lower(fns{k});
        if contains(nm,'stylus')||contains(nm,'shmm')||contains(nm,'probe')||contains(nm,'pointer')
            stylusKey = fns{k}; break;
        end
    end
    assert(~isempty(stylusKey), 'No stylus/probe body in %s', fname);
    nF = size(P.(stylusKey).T, 3); L_acc = zeros(3,1); n = 0;
    for f = 1:nF
        Ts = P.(stylusKey).T(:,:,f); Tb = P.(boneName).T(:,:,f);
        if any(isnan(Ts(:)))||any(isnan(Tb(:))), continue; end
        tipW = Ts*[tipOffset(:);1]; tipB = Tb\tipW;
        L_acc = L_acc + tipB(1:3); n = n+1;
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
            Q = raw(:, c:c+3); Pxyz = raw(:, c+4:c+6);
            nF = size(Q,1); T = nan(4,4,nF);
            for f = 1:nF
                if any(isnan(Q(f,:)))||any(isnan(Pxyz(f,:))), continue; end
                R = quat2rotmScalarFirst(Q(f,:));
                Th = eye(4); Th(1:3,1:3)=R; Th(1:3,4)=Pxyz(f,:)';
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