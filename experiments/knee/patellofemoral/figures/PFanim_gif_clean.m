% PFanim_gif_clean.m
% -------------------------------------------------------------------------
% Single-panel patellofemoral animation -> GIF for slides.
%
% Combines:
%   * kinematics / motion-trial playback from animate_kinematics_live.m
%   * the clean single-frame look from PFcontact_frame1_digitisation.m
%     (femur solid, patella transparent, red contact, axis off, white bg)
%
% Differences vs the originals:
%   - NO side graph, NO landmarks, NO JCS triads, NO buttons.
%   - tolerance fixed at 1.5 mm.
%   - camera VIEW and START FRAME are exposed as settings so you control
%     how the exported GIF is framed and where it begins.
%   - saves a looping GIF (and optionally an MP4) you can paste into slides.
% -------------------------------------------------------------------------

clear; clc; close all;

%% ============================ SETTINGS ==================================

% ---- VIEW / FRAMING (this is what controls how the GIF looks) -----------
% Either pick a named preset, or leave VIEW_PRESET = '' and set viewAz/viewEl.
%   Anterior=[0 0]  Posterior=[180 0]  Lateral=[90 0]  Medial=[-90 0]
%   Distal/Axial=[0 -90]  Proximal=[0 90]  Default3D=[35 20]
VIEW_PRESET = 'Default3D';     % '' to use viewAz/viewEl below instead
viewAz      = 35;              % azimuth  (deg) used only if VIEW_PRESET = ''
viewEl      = 20;              % elevation(deg) used only if VIEW_PRESET = ''

% ---- WHERE THE ANIMATION STARTS / STOPS ---------------------------------
START_FRAME = 1;     % first frame of the trial to animate from
maxFrame    = [];   % last frame ( [] = run to end of trial )
frameStride = 10;    % step between rendered frames (smaller = smoother/slower)

% ---- contact tolerance (mm) ---------------------------------------------
tol = 1.5;

% ---- look ----------------------------------------------------------------
femAlpha     = 1.00;            % femur solid
patAlpha     = 0.30;            % patella transparent
contactColor = [1.0 0.10 0.10];
femColor     = [0.92 0.88 0.78];
patColor     = [0.55 0.78 0.96];
contactLift  = 0.4;            % mm: lift contact patches proud of surface
followBones  = true;           % keep bones centred as they translate

% ---- GIF / video output --------------------------------------------------
saveGIF       = true;
saveMP4       = false;
videoFPS      = 10;            % playback speed of the GIF
extraPauseSec = 0.0;          % extra hold per frame (slows GIF further)

% =========================================================================
% Resolve view angle from preset if one was chosen
presets = struct('Anterior',[0 0],'Posterior',[180 0],'Lateral',[90 0], ...
                 'Medial',[-90 0],'DistalAxial',[0 -90],'Proximal',[0 90], ...
                 'Default3D',[35 20]);
key = regexprep(VIEW_PRESET,'[^A-Za-z0-9]','');   % 'Distal/Axial' -> 'DistalAxial'
if ~isempty(key) && isfield(presets,key)
    viewAz = presets.(key)(1);
    viewEl = presets.(key)(2);
end

%% ============================ PATHS / TRIAL =============================
projectRoot = project_root();
if isempty(projectRoot), projectRoot = pwd; end

kinCandidates = { ...
    fullfile(projectRoot, 'data', '10.MMO10'), ...
    fullfile(projectRoot, 'data', 'MMO-10_2024_10_17_105748'), ...
    fullfile(projectRoot, 'kinematics_data', 'MMO-10_2024_10_17_105748'), ...
    fullfile(projectRoot, 'kinematics_data_v2', 'MMO-10_2024_10_17_105748'), ...
    fullfile(projectRoot, 'MMO-10_2024_10_17_105748') ...
};
kinDir = '';
for k = 1:numel(kinCandidates)
    if exist(kinCandidates{k},'dir')==7, kinDir = kinCandidates{k}; break; end
end
assert(~isempty(kinDir), 'No kinematics directory found.');
fprintf('Using kinematics directory: %s\n', kinDir);

modelDir   = fullfile(projectRoot, 'model');
femurStl   = fullfile(modelDir, 'MMO10_FemurModel_Coordinate.stl');
patellaStl = fullfile(modelDir, 'MMO10_PatellaModel.stl');

stem = 'MMO-10_2024_10_17_105748';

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

outDir = fullfile(projectRoot, 'out_PFcontact');
if ~exist(outDir,'dir'), mkdir(outDir); end
stamp    = datestr(now,'yyyymmdd_HHMMSS');
movieTag = sprintf('PFanim_%s_%s', fid_motion, stamp);

%% ============================ LOAD STLS =================================
fprintf('\n== Loading STLs ==\n');
[F_fem, V_fem] = loadStlMesh(femurStl,   'femur');
[F_pat, V_pat] = loadStlMesh(patellaStl, 'patella');

%% ====================== EXTRACT LANDMARKS (for frames only) =============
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
else
    nFramesUsed = nFrames;
end
START_FRAME = max(1, min(START_FRAME, nFramesUsed));
frameIdx = START_FRAME:frameStride:nFramesUsed;
nA = numel(frameIdx);
fprintf('  %d frames total, animating %d (frames %d..%d, stride %d)\n', ...
        nFrames, nA, START_FRAME, nFramesUsed, frameStride);

% Flexion mapping kept consistent with the original (0 deg at frame 1)
maxFlexionDeg = 120;
degPerFrame   = maxFlexionDeg / max(nFramesUsed - 1, 1);
flexionAngle  = (frameIdx(:) - 1) * degPerFrame;

%% ============== BUILD BODIES ONCE =======================================
femBody = buildBodyStruct(F_fem, V_fem);
femBody.faceNormals = faceNormalsFromFV(F_fem, V_fem);
femBody.kdtreeFaces = KDTreeSearcher(femBody.centroids);
femBody.bbox        = [min(V_fem); max(V_fem)]';

patBody = buildBodyStruct(F_pat, V_pat);
patBody.faceNormals = faceNormalsFromFV(F_pat, V_pat);
patBody.kdtreeFaces = KDTreeSearcher(patBody.centroids);
patBody.bbox        = [min(V_pat); max(V_pat)]';

V_pat0 = V_pat; cPat0 = patBody.centroids; areaPat0 = patBody.areas; NormPat0 = patBody.faceNormals;
V_fem0 = V_fem; cFem0 = femBody.centroids; areaFem0 = femBody.areas; NormFem0 = femBody.faceNormals;

%% ===================== AXIS BOUNDS (quick scan) =========================
mn = inf(1,3); mx = -inf(1,3);
for k = 1:nA
    f = frameIdx(k);
    Tf = M.Femur.T(:,:,f); Tp = M.Patella.T(:,:,f);
    if any(~isfinite(Tf(:))) || any(~isfinite(Tp(:))), continue; end
    Vf = transformPoints(V_fem, Tf * trackerT_anat_fem);
    Vp = transformPoints(V_pat, Tp * trackerT_anat_pat);
    mn = min(mn, min([Vf;Vp])); mx = max(mx, max([Vf;Vp]));
end
pad = 20; mn = mn - pad; mx = mx + pad;

%% ========================== SINGLE-PANEL FIGURE ========================
fig = figure('Color','w','Position',[80 60 1000 850],'Name',movieTag, ...
             'Renderer','opengl','NumberTitle','off');
ax = axes('Parent',fig,'Position',[0.04 0.04 0.92 0.92]);
hold(ax,'on'); axis(ax,'equal','vis3d','off');
if ~followBones
    set(ax,'XLim',[mn(1) mx(1)],'YLim',[mn(2) mx(2)],'ZLim',[mn(3) mx(3)]);
end
view(ax, viewAz, viewEl);

hFem = patch(ax,'Faces',F_fem,'Vertices',V_fem, ...
    'FaceColor',femColor,'EdgeColor','none','FaceAlpha',femAlpha, ...
    'FaceLighting','gouraud','AmbientStrength',0.5,'DiffuseStrength',0.6, ...
    'SpecularStrength',0.2);
hPat = patch(ax,'Faces',F_pat,'Vertices',V_pat, ...
    'FaceColor',patColor,'EdgeColor','none','FaceAlpha',patAlpha, ...
    'FaceLighting','gouraud','AmbientStrength',0.5,'DiffuseStrength',0.6, ...
    'SpecularStrength',0.2);

hContactFem = patch(ax,'Faces',[],'Vertices',V_fem, ...
    'FaceColor',contactColor,'EdgeColor','k','LineWidth',0.3, ...
    'FaceAlpha',1.0,'FaceLighting','none');
hContactPat = patch(ax,'Faces',[],'Vertices',V_pat, ...
    'FaceColor',contactColor,'EdgeColor','k','LineWidth',0.3, ...
    'FaceAlpha',1.0,'FaceLighting','none');

camlight(ax,'headlight'); lighting(ax,'gouraud'); material(ax,'dull');

%% ========================== VIDEO WRITER ================================
if saveMP4
    vidFile = fullfile(outDir,[movieTag '.mp4']);
    vw = VideoWriter(vidFile,'MPEG-4'); vw.FrameRate = videoFPS; vw.Quality = 90;
    open(vw);
end
if saveGIF, gifFile = fullfile(outDir,[movieTag '.gif']); end

%% ========================== RENDER LOOP =================================
fprintf('\n== Animating ==\n'); tic;
lastGoodCamTarget = mean([mn;mx],1);

for k = 1:nA
    f = frameIdx(k);
    Tfem_track = M.Femur.T(:,:,f);
    Tpat_track = M.Patella.T(:,:,f);

    if any(~isfinite(Tfem_track(:))) || any(~isfinite(Tpat_track(:)))
        drawnow;
        if saveMP4, writeVideo(vw, getframe(fig)); end
        continue;   % skip dropouts
    end

    wT_anatFem = Tfem_track * trackerT_anat_fem;
    wT_anatPat = Tpat_track * trackerT_anat_pat;

    Vf_world = transformPoints(V_fem, wT_anatFem);
    Vp_world = transformPoints(V_pat, wT_anatPat);

    % patella in femur frame
    femT_pat = wT_anatFem \ wT_anatPat;
    R_fp = femT_pat(1:3,1:3); t_fp = femT_pat(1:3,4)';
    Vp_in_fem   = V_pat0   * R_fp' + t_fp;
    cPat_in_fem = cPat0    * R_fp' + t_fp;
    Npat_in_fem = NormPat0 * R_fp';

    % femur in patella frame
    patT_fem = wT_anatPat \ wT_anatFem;
    R_pf = patT_fem(1:3,1:3); t_pf = patT_fem(1:3,4)';
    Vf_in_pat   = V_fem0   * R_pf' + t_pf;
    cFem_in_pat = cFem0    * R_pf' + t_pf;
    Nfem_in_pat = NormFem0 * R_pf';

    slaveA = struct('F',F_pat,'V',Vp_in_fem,'centroids',cPat_in_fem, ...
        'areas',areaPat0,'faceNormals',Npat_in_fem, ...
        'bbox',[min(Vp_in_fem); max(Vp_in_fem)]');
    slaveB = struct('F',F_fem,'V',Vf_in_pat,'centroids',cFem_in_pat, ...
        'areas',areaFem0,'faceNormals',Nfem_in_pat, ...
        'bbox',[min(Vf_in_pat); max(Vf_in_pat)]');

    mFem = []; mPat = [];
    try
        resA = computeContactArea_STS_hybrid(femBody, slaveA, tol); mPat = resA.contactMask;
        resB = computeContactArea_STS_hybrid(patBody, slaveB, tol); mFem = resB.contactMask;
    catch ME
        warning('Contact calc failed at frame %d: %s', f, ME.message);
    end

    % lift contact patches proud of the surface so they read clearly
    Nf_vert = vertexNormalsFromFV(F_fem, Vf_world);
    Np_vert = vertexNormalsFromFV(F_pat, Vp_world);
    Vf_contact = Vf_world + contactLift * Nf_vert;
    Vp_contact = Vp_world + contactLift * Np_vert;

    set(hFem,'Vertices',Vf_world);
    set(hPat,'Vertices',Vp_world);
    if ~isempty(mFem) && any(mFem)
        set(hContactFem,'Faces',F_fem(mFem,:),'Vertices',Vf_contact);
    else
        set(hContactFem,'Faces',[]);
    end
    if ~isempty(mPat) && any(mPat)
        set(hContactPat,'Faces',F_pat(mPat,:),'Vertices',Vp_contact);
    else
        set(hContactPat,'Faces',[]);
    end

    if followBones
        camTgt = 0.5*(wT_anatFem(1:3,4)' + wT_anatPat(1:3,4)');
        if all(isfinite(camTgt)), lastGoodCamTarget = camTgt; end
        camtarget(ax, lastGoodCamTarget);
        view(ax, viewAz, viewEl);   % hold the chosen angle while following
        camva(ax, 8);
    end

    drawnow;

    if saveMP4, writeVideo(vw, getframe(fig)); end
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
        fprintf('  frame %d/%d  elapsed %.1fs\n', k, nA, toc);
    end
end

if saveMP4, close(vw); fprintf('\nSaved MP4: %s\n', vidFile); end
if saveGIF,            fprintf('\nSaved GIF: %s\n', gifFile); end


%% =========================================================================
%% HELPER FUNCTIONS
%% =========================================================================

function N = faceNormalsFromFV(F,V)
    v1 = V(F(:,1),:); v2 = V(F(:,2),:); v3 = V(F(:,3),:);
    N = cross(v2 - v1, v3 - v1, 2);
    nrm = sqrt(sum(N.^2,2)); nrm(nrm==0) = 1;
    N = N ./ nrm;
end

function VN = vertexNormalsFromFV(F, V)
    v1 = V(F(:,1),:); v2 = V(F(:,2),:); v3 = V(F(:,3),:);
    FN = cross(v2 - v1, v3 - v1, 2);
    nV = size(V,1); VN = zeros(nV,3);
    for k = 1:3
        VN(:,1) = VN(:,1) + accumarray(F(:,k), FN(:,1), [nV 1]);
        VN(:,2) = VN(:,2) + accumarray(F(:,k), FN(:,2), [nV 1]);
        VN(:,3) = VN(:,3) + accumarray(F(:,k), FN(:,3), [nV 1]);
    end
    nrm = sqrt(sum(VN.^2,2)); nrm(nrm==0) = 1;
    VN = VN ./ nrm;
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