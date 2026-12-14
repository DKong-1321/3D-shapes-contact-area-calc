% animate_kinematics_live.m
% -------------------------------------------------------------------------
% Animate the femur + patella STLs through the motion trial, with a live
% contact-area-vs-flexion-angle graph alongside the 3D view.
%
% Assumes knee flexion increases linearly from 0 deg at frame 1 to 120 deg
% at the last animated frame (nFramesUsed, controlled by maxFrame).
%
% Uses computeContactArea_STS_hybrid. To get a red highlight on BOTH bones
% the contact function is called twice per frame with master/slave swapped
% (each call returns a mask for its slave). The KD-trees on both bones are
% built ONCE outside the loop and reused, so this is still cheap.
% -------------------------------------------------------------------------

clear; clc; close all;

%% ============================ SETTINGS ==================================

projectRoot = project_root();
if isempty(projectRoot), projectRoot = pwd; end

kinCandidates = { ...
    fullfile(projectRoot, 'data', '10.MMO10'), ... %9.MMO09, 10.MMO10, 11.MMO11, 13.MMO13%
    fullfile(projectRoot, 'data', 'MMO-10_2024_10_17_105748'), ...%MMO-11_2024_10_29_104837, MMO-13_2025_01_15_111909, MMO-10_2024_10_17_105748, MMO-09_2025_01_23_154551%
    fullfile(projectRoot, 'kinematics_data', 'MMO-10_2024_10_17_105748'), ...
    fullfile(projectRoot, 'kinematics_data_v2', 'MMO-10_2024_10_17_105748'), ...
    fullfile(projectRoot, 'MMO-10_2024_10_17_105748') ...
};
kinDir = '';
for k = 1:numel(kinCandidates)
if exist(kinCandidates{k},'dir')==7, kinDir = kinCandidates{k}; break; end
end
fprintf('Using kinematics directory: %s\n', kinDir);
modelDir   = fullfile(projectRoot, 'model');
femurStl   = fullfile(modelDir, 'MMO10_FemurModel_Coordinate.stl');
%MMO11-FemurModel.stl, MMO09_FemurModel_Coordinate.stl, MMO13_FemurModel_Coordinate.stl%
patellaStl = fullfile(modelDir, 'MMO10_PatellaModel.stl');
%MMO11-PatellaModel.stl, MMO09_PatellaModel.stl, MMO13_PatellaModel.stl%
stem = 'MMO-10_2024_10_17_105748';
%MMO-09_2025_01_23_154551 (128,129,133,131,135,137,136,144)%
%MMO-11_2024_10_29_104837 (001,002,005,004,007,008,009,015)%
%MMO-13_2025_01_15_111909 (001,002,005,004,014,013,012,024)%
fid_femur_prox = '001';
fid_femur_med  = '002';
fid_femur_lat  = '003';
fid_pat_med    = '009';
fid_pat_lat    = '007';
fid_pat_dist   = '012';
fid_pat_prox   = '011';
fid_motion     = '019';

right_knee      = false;
stylusTipOffset = [0 0 0];

% --- animation options ---------------------------------------------------
frameStride    = 50;
videoFPS       = 10;
extraPauseSec  = 0.10;
saveMP4        = true;
saveGIF        = false;
followBones    = true;
showLandmarks  = true;
viewAngle      = [35, 20];
outDir         = fullfile(projectRoot, 'out_PFcontact');
if ~exist(outDir,'dir'), mkdir(outDir); end
stamp = datestr(now,'yyyymmdd_HHMMSS');
movieTag = sprintf('PFanim_%s_%s', fid_motion, stamp);

% --- max frame cap: [] for no cap, or set to a frame number to stop early ---
%     (useful e.g. to animate only the forward flexion stroke before the
%     contact-loss region, or to skip a noisy tail of the trial)
maxFrame = 801;

% --- flexion mapping (linear from 0 deg at frame 1 to maxFlexionDeg at nFramesUsed) ---
maxFlexionDeg = 120;

% --- contact area options ------------------------------------------------
tol = 0.0;    % mm proximity tolerance (passed positionally to hybrid)

% --- visual style --------------------------------------------------------
boneAlpha     = 0.35;
contactColor  = [1.0 0.10 0.10];
femColor      = [0.92 0.88 0.78];
patColor      = [0.55 0.78 0.96];

%% ============================ LOAD STLS =================================
fprintf('\n== Loading STLs ==\n');
[F_fem, V_fem] = loadStlMesh(femurStl,   'femur');
[F_pat, V_pat] = loadStlMesh(patellaStl, 'patella');

%% ====================== EXTRACT LANDMARKS ===============================
fprintf('\n== Extracting digitised landmarks ==\n');
fL_med  = digitiseLandmark(kinDir, stem, fid_femur_med,  'Femur',   stylusTipOffset);
fL_lat  = digitiseLandmark(kinDir, stem, fid_femur_lat,  'Femur',   stylusTipOffset);
fL_prox = digitiseLandmark(kinDir, stem, fid_femur_prox, 'Femur',   stylusTipOffset);
pL_med  = digitiseLandmark(kinDir, stem, fid_pat_med,   'Patella', stylusTipOffset);
pL_lat  = digitiseLandmark(kinDir, stem, fid_pat_lat,   'Patella', stylusTipOffset);
pL_dist = digitiseLandmark(kinDir, stem, fid_pat_dist,  'Patella', stylusTipOffset);
pL_prox = digitiseLandmark(kinDir, stem, fid_pat_prox,  'Patella', stylusTipOffset);

%% ============== BUILD BODY-FIXED FRAMES =================================
[trackerT_anat_fem, ~] = defineBodyFixedFrameFemur_v2( ...
    fL_med(:)', fL_lat(:)', fL_prox(:)', right_knee);
[trackerT_anat_pat, ~] = defineBodyFixedFramePatella_4points( ...
    pL_med(:)', pL_lat(:)', pL_dist(:)', pL_prox(:)', right_knee);

%% ========================== LOAD MOTION TRIAL ===========================
fprintf('\n== Loading motion trial %s ==\n', fid_motion);
M = readRigidBodyPoses(fullfile(kinDir, sprintf('%s_%s_6d.csv', stem, fid_motion)));
nFrames = size(M.Femur.T, 3);
if ~isempty(maxFrame)
    nFramesUsed = min(nFrames, maxFrame);
    fprintf('  Max-frame cap applied: animating up to frame %d of %d.\n', nFramesUsed, nFrames);
else
    nFramesUsed = nFrames;
end
frameIdx = 1:frameStride:nFramesUsed;
nA = numel(frameIdx);
fprintf('  %d frames total, animating %d (stride %d) at %d fps + %.2fs pause\n', ...
        nFrames, nA, frameStride, videoFPS, extraPauseSec);

%% ============== FLEXION-ANGLE MAPPING ===================================
% Linear: 0 deg at frame 1, maxFlexionDeg at frame nFramesUsed.
% degPerFrame is the per-frame angular increment; flexionAngle(k) is the
% angle at the k-th sampled frame in frameIdx.
degPerFrame  = maxFlexionDeg / max(nFramesUsed - 1, 1);
flexionAngle = (frameIdx(:) - 1) * degPerFrame;     % deg, per sampled frame
fprintf('  Flexion mapping: 0 deg at frame 1 to %.0f deg at frame %d (%.4f deg/frame)\n', ...
        maxFlexionDeg, nFramesUsed, degPerFrame);

%% ============== BUILD BODIES ONCE (both as potential masters) ===========
fprintf('\n== Pre-building both bodies (KD-tree + face normals) ==\n');

% Femur in its own body frame
femBody = buildBodyStruct(F_fem, V_fem);
femBody.faceNormals = faceNormalsFromFV(F_fem, V_fem);
femBody.kdtreeFaces = KDTreeSearcher(femBody.centroids);
femBody.bbox        = [min(V_fem); max(V_fem)]';

% Patella in its own body frame
patBody = buildBodyStruct(F_pat, V_pat);
patBody.faceNormals = faceNormalsFromFV(F_pat, V_pat);
patBody.kdtreeFaces = KDTreeSearcher(patBody.centroids);
patBody.bbox        = [min(V_pat); max(V_pat)]';

% Cache body-frame quantities for cheap rigid-transform reuse
V_pat0    = V_pat;     cPat0 = patBody.centroids;
areaPat0  = patBody.areas;  NormPat0 = patBody.faceNormals;

V_fem0    = V_fem;     cFem0 = femBody.centroids;
areaFem0  = femBody.areas;  NormFem0 = femBody.faceNormals;

%% ===================== AXIS BOUNDS (one quick scan) =====================
mn =  inf(1,3); mx = -inf(1,3);
for k = 1:nA
    f = frameIdx(k);
    Tf = M.Femur.T(:,:,f);
    Tp = M.Patella.T(:,:,f);
    if any(~isfinite(Tf(:))) || any(~isfinite(Tp(:))), continue; end
    wT_anatFem = Tf * trackerT_anat_fem;
    wT_anatPat = Tp * trackerT_anat_pat;
    Vf = transformPoints(V_fem, wT_anatFem);
    Vp = transformPoints(V_pat, wT_anatPat);
    mn = min(mn, min([Vf;Vp])); mx = max(mx, max([Vf;Vp]));
end
pad = 20; mn = mn - pad; mx = mx + pad;

%% ========================== TWO-PANEL FIGURE ============================
fig = figure('Color','w','Position',[60 60 1500 750],'Name',movieTag);

ax3D = subplot('Position',[0.04 0.08 0.55 0.86]);
hold(ax3D,'on'); axis(ax3D,'equal'); grid(ax3D,'on'); box(ax3D,'on');
xlabel(ax3D,'X (mm)'); ylabel(ax3D,'Y (mm)'); zlabel(ax3D,'Z (mm)');
view(ax3D, viewAngle(1), viewAngle(2));
set(ax3D,'XLim',[mn(1) mx(1)],'YLim',[mn(2) mx(2)],'ZLim',[mn(3) mx(3)]);

hFem = patch(ax3D, 'Faces',F_fem,'Vertices',V_fem, ...
    'FaceColor',femColor,'EdgeColor','none','FaceAlpha',boneAlpha, ...
    'FaceLighting','gouraud','AmbientStrength',0.5,'DiffuseStrength',0.6);
hPat = patch(ax3D, 'Faces',F_pat,'Vertices',V_pat, ...
    'FaceColor',patColor,'EdgeColor','none','FaceAlpha',boneAlpha, ...
    'FaceLighting','gouraud','AmbientStrength',0.5,'DiffuseStrength',0.6);

hContactFem = patch(ax3D, 'Faces',[],'Vertices',V_fem, ...
    'FaceColor',contactColor,'EdgeColor','k','LineWidth',0.3,'FaceAlpha',1.0);
hContactPat = patch(ax3D, 'Faces',[],'Vertices',V_pat, ...
    'FaceColor',contactColor,'EdgeColor','k','LineWidth',0.3,'FaceAlpha',1.0);

if showLandmarks
    hLm1 = scatter3(ax3D, nan,nan,nan, 40,'r','filled','MarkerEdgeColor','k');
    hLm2 = scatter3(ax3D, nan,nan,nan, 40,'m','filled','MarkerEdgeColor','k');
end
camlight(ax3D,'headlight');
hTitle = title(ax3D, '', 'FontSize', 12);

A_contact = nan(nA,1);

axA  = subplot('Position',[0.66 0.12 0.31 0.78]);
hold(axA,'on'); grid(axA,'on'); box(axA,'on');
hLineLive   = plot(axA, nan, nan, '-', 'Color',[0.85 0.10 0.10], 'LineWidth',1.8);
hMarkerLive = plot(axA, nan, nan, 'o', ...
    'MarkerFaceColor',[0.85 0.10 0.10], 'MarkerEdgeColor','k', 'MarkerSize',7);
xlabel(axA, 'Knee flexion (deg)'); ylabel(axA, 'Contact area (mm^2)');
title(axA, sprintf('PF contact area  |  tol = %.2f mm', tol), 'FontSize', 11);
xlim(axA, [0 maxFlexionDeg]);
ylim(axA, [0 1]);

%% ========================== VIDEO WRITER ================================
if saveMP4
    vidFile = fullfile(outDir, [movieTag '.mp4']);
    vw = VideoWriter(vidFile,'MPEG-4');
    vw.FrameRate = videoFPS;
    vw.Quality   = 90;
    open(vw);
end
if saveGIF, gifFile = fullfile(outDir, [movieTag '.gif']); end

%% ========================== LIVE RENDER LOOP ============================
fprintf('\n== Animating (hybrid contact computed live) ==\n');
tic;
yMaxSeen = 1;
lastGoodCamTarget = mean([mn;mx],1);

for k = 1:nA
    f = frameIdx(k);
    curFlex = flexionAngle(k);

    % --- pose for this frame ---
    Tfem_track = M.Femur.T(:,:,f);
    Tpat_track = M.Patella.T(:,:,f);

    % Skip frames with invalid tracking (NaN markers / dropouts)
    if any(~isfinite(Tfem_track(:))) || any(~isfinite(Tpat_track(:)))
        A_contact(k) = NaN;
        set(hLineLive,   'XData', flexionAngle(1:k), 'YData', A_contact(1:k));
        set(hMarkerLive, 'XData', curFlex,           'YData', NaN);
        set(hTitle, 'String', sprintf( ...
            'Trial %s   frame %d / %d   flex = %.1f deg   [tracking dropout]', ...
            fid_motion, f, nFrames, curFlex));
        drawnow;
        if saveMP4, writeVideo(vw, getframe(fig)); end
        if extraPauseSec > 0, pause(extraPauseSec); end
        if mod(k, max(1,round(nA/10)))==0 || k==nA
            fprintf('  frame %d/%d  [dropout]  elapsed %.1fs\n', k, nA, toc);
        end
        continue;
    end

    wT_anatFem = Tfem_track * trackerT_anat_fem;
    wT_anatPat = Tpat_track * trackerT_anat_pat;

    % --- world-frame vertices for rendering ---
    Vf_world = transformPoints(V_fem, wT_anatFem);
    Vp_world = transformPoints(V_pat, wT_anatPat);

    % --- patella expressed in femur body frame ---
    femT_pat = wT_anatFem \ wT_anatPat;
    R_fp = femT_pat(1:3,1:3); t_fp = femT_pat(1:3,4)';
    Vp_in_fem    = V_pat0   * R_fp' + t_fp;
    cPat_in_fem  = cPat0    * R_fp' + t_fp;
    Npat_in_fem  = NormPat0 * R_fp';

    % --- femur expressed in patella body frame ---
    patT_fem = wT_anatPat \ wT_anatFem;
    R_pf = patT_fem(1:3,1:3); t_pf = patT_fem(1:3,4)';
    Vf_in_pat    = V_fem0   * R_pf' + t_pf;
    cFem_in_pat  = cFem0    * R_pf' + t_pf;
    Nfem_in_pat  = NormFem0 * R_pf';

    % --- Query 1: femur=master, patella=slave -> mask on PATELLA ---
    slaveA  = struct('F',F_pat, 'V',Vp_in_fem, ...
                     'centroids',cPat_in_fem, 'areas',areaPat0, ...
                     'faceNormals',Npat_in_fem, ...
                     'bbox',[min(Vp_in_fem); max(Vp_in_fem)]');

    % --- Query 2: patella=master, femur=slave -> mask on FEMUR ---
    slaveB  = struct('F',F_fem, 'V',Vf_in_pat, ...
                     'centroids',cFem_in_pat, 'areas',areaFem0, ...
                     'faceNormals',Nfem_in_pat, ...
                     'bbox',[min(Vf_in_pat); max(Vf_in_pat)]');

    mFem = []; mPat = []; curA = 0;
    try
        resA = computeContactArea_STS_hybrid(femBody, slaveA, tol);
        mPat = resA.contactMask;     % slave was patella

        resB = computeContactArea_STS_hybrid(patBody, slaveB, tol);
        mFem = resB.contactMask;     % slave was femur

        curA = 0.5 * (resA.contactArea + resB.contactArea);
    catch ME
        warning('Contact calc failed at frame %d: %s', k, ME.message);
    end
    A_contact(k) = curA;

    % --- update 3D handles in place ---
    set(hFem, 'Vertices', Vf_world);
    set(hPat, 'Vertices', Vp_world);

    if ~isempty(mFem) && any(mFem)
        set(hContactFem, 'Faces', F_fem(mFem,:), 'Vertices', Vf_world);
    else
        set(hContactFem, 'Faces', []);
    end
    if ~isempty(mPat) && any(mPat)
        set(hContactPat, 'Faces', F_pat(mPat,:), 'Vertices', Vp_world);
    else
        set(hContactPat, 'Faces', []);
    end

    if showLandmarks
        toW = @(T,L) (T * [L(:);1]);
        lms = [toW(Tfem_track,fL_med),  toW(Tfem_track,fL_lat), ...
               toW(Tfem_track,fL_prox), toW(Tpat_track,pL_med), ...
               toW(Tpat_track,pL_lat),  toW(Tpat_track,pL_dist), ...
               toW(Tpat_track,pL_prox)]';
        lms = lms(:,1:3);
        set(hLm1, 'XData',lms(1:3,1),'YData',lms(1:3,2),'ZData',lms(1:3,3));
        set(hLm2, 'XData',lms(4:7,1),'YData',lms(4:7,2),'ZData',lms(4:7,3));
    end

    if followBones
        camTgt = 0.5*(wT_anatFem(1:3,4)' + wT_anatPat(1:3,4)');
        if all(isfinite(camTgt))
            lastGoodCamTarget = camTgt;
        end
        camtarget(ax3D, lastGoodCamTarget);
        camva(ax3D, 8);
    end

    set(hTitle, 'String', sprintf( ...
        'Trial %s   frame %d / %d   flex = %.1f deg   A = %.1f mm^2', ...
        fid_motion, f, nFrames, curFlex, curA));

    set(hLineLive,   'XData', flexionAngle(1:k), 'YData', A_contact(1:k));
    set(hMarkerLive, 'XData', curFlex,           'YData', A_contact(k));
    if curA > yMaxSeen
        yMaxSeen = curA;
        ylim(axA, [0 1.1*yMaxSeen]);
    end

    drawnow;

    if saveMP4
        writeVideo(vw, getframe(fig));
    end
    if saveGIF
        frame = getframe(fig);
        [Aind, map] = rgb2ind(frame2im(frame), 256);
        if k == 1
            imwrite(Aind, map, gifFile, 'gif', 'LoopCount', Inf, ...
                    'DelayTime', 1/videoFPS + extraPauseSec);
        else
            imwrite(Aind, map, gifFile, 'gif', 'WriteMode', 'append', ...
                    'DelayTime', 1/videoFPS + extraPauseSec);
        end
    end

    if extraPauseSec > 0, pause(extraPauseSec); end

    if mod(k, max(1,round(nA/10)))==0 || k==nA
        fprintf('  frame %d/%d  (flex=%.1f deg, A=%.2f mm^2, mFem=%d, mPat=%d, elapsed %.1fs)\n', ...
                k, nA, curFlex, curA, nnz(mFem), nnz(mPat), toc);
    end
end

if saveMP4, close(vw); fprintf('\nSaved MP4: %s\n', vidFile); end
if saveGIF,            fprintf('Saved GIF: %s\n', gifFile); end

%% ============================ SAVE CONTACT CSV ==========================
T = table(frameIdx(:), frameIdx(:)/100, flexionAngle, A_contact, ...
          'VariableNames', {'frame','time_s','flexion_deg','A_mm2'});
csvPath = fullfile(outDir, [movieTag '_contactArea.csv']);
writetable(T, csvPath);
fprintf('Saved contact-area CSV: %s\n', csvPath);

figure('Color','w','Position',[100 100 900 450]);
plot(flexionAngle, A_contact, '-o', 'LineWidth', 1.4);
xlabel('Knee flexion (deg)'); ylabel('Contact area (mm^2)');
title(sprintf('PF contact area  |  trial %s  |  tol %.2f mm', fid_motion, tol));
grid on;
xlim([0 maxFlexionDeg]);
saveas(gcf, fullfile(outDir, [movieTag '_contactArea.png']));


%% =========================================================================
%% HELPER FUNCTIONS
%% =========================================================================

function N = faceNormalsFromFV(F,V)
    v1 = V(F(:,1),:);
    v2 = V(F(:,2),:);
    v3 = V(F(:,3),:);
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

function Vw = transformPoints(V, T)
    Vh = [V, ones(size(V,1),1)] * T';
    Vw = Vh(:,1:3);
end