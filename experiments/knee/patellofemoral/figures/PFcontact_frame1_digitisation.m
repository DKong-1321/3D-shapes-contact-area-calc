% PFcontact_frame1_digitisation.m
% -------------------------------------------------------------------------
% Single-frame patellofemoral viewer (based on PFcontact_singleFrame_interactive.m)
% with the digitised landmarks and the anatomical coordinate frames added.
%
% Changes vs the original:
%   (1) TARGET_FRAME set to 1.
%   (2) New block "DIGITISATION LANDMARKS + ANATOMICAL FRAMES" added to the
%       figure: landmarks transformed into world coords at this frame and
%       plotted, plus a red/green/blue triad for each bone's anatomical JCS.
%   (3) Local helper drawFrame() added.
% -------------------------------------------------------------------------

clear; clc; close all;

%% ============================ SETTINGS ==================================

% ---- WHICH FRAME TO RENDER ----------------------------------------------
TARGET_FRAME = 1;     % <<< frame 1 (if it has tracking dropouts, bump to first valid frame)
% -------------------------------------------------------------------------

projectRoot = project_root();
if isempty(projectRoot), projectRoot = pwd; end

kinCandidates = { ...
    fullfile(projectRoot, 'data', '11.MMO11'), ...
    fullfile(projectRoot, 'data', 'MMO-11_2024_10_29_104837'), ...
    fullfile(projectRoot, 'kinematics_data', 'MMO-11_2024_10_29_104837'), ...
    fullfile(projectRoot, 'kinematics_data_v2', 'MMO-11_2024_10_29_104837'), ...
    fullfile(projectRoot, 'MMO-11_2024_10_29_104837') ...
};
kinDir = '';
for k = 1:numel(kinCandidates)
    if exist(kinCandidates{k},'dir')==7, kinDir = kinCandidates{k}; break; end
end
assert(~isempty(kinDir), 'No kinematics directory found.');
fprintf('Using kinematics directory: %s\n', kinDir);

modelDir   = fullfile(projectRoot, 'model');
femurStl   = fullfile(modelDir, 'MMO11-FemurModel.stl');
patellaStl = fullfile(modelDir, 'MMO11-PatellaModel.stl');

stem = 'MMO-11_2024_10_29_104837';

fid_femur_prox = '001';
fid_femur_med  = '002';
fid_femur_lat  = '005';
fid_pat_med    = '004';
fid_pat_lat    = '007';
fid_pat_dist   = '008';
fid_pat_prox   = '009';
fid_motion     = '015';

right_knee      = false;
stylusTipOffset = [0 0 0];

% --- contact tolerance (mm) ---
tol = 1.5;

% --- visual style ---
femAlpha        = 1.00;   % femur opaque
patAlpha        = 0.30;   % patella see-through so contact shows through
boneAlphaSolid  = 1.00;
boneAlphaTransp = 0.30;
contactColor  = [1.0 0.10 0.10];
femColor      = [0.92 0.88 0.78];
patColor      = [0.55 0.78 0.96];

contactLift   = 0.4;

% --- output ---
outDir = fullfile(projectRoot, 'out_PFcontact', 'snapshots');
if ~exist(outDir,'dir'), mkdir(outDir); end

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
fprintf('  %d total frames in trial. Target frame = %d.\n', nFrames, TARGET_FRAME);

assert(TARGET_FRAME >= 1 && TARGET_FRAME <= nFrames, ...
    'TARGET_FRAME (%d) out of range [1, %d].', TARGET_FRAME, nFrames);

%% ============== BUILD BODIES ============================================
femBody = buildBodyStruct(F_fem, V_fem);
femBody.faceNormals = faceNormalsFromFV(F_fem, V_fem);
femBody.kdtreeFaces = KDTreeSearcher(femBody.centroids);
femBody.bbox        = [min(V_fem); max(V_fem)]';

patBody = buildBodyStruct(F_pat, V_pat);
patBody.faceNormals = faceNormalsFromFV(F_pat, V_pat);
patBody.kdtreeFaces = KDTreeSearcher(patBody.centroids);
patBody.bbox        = [min(V_pat); max(V_pat)]';

V_pat0   = V_pat;  cPat0 = patBody.centroids;
areaPat0 = patBody.areas;  NormPat0 = patBody.faceNormals;
V_fem0   = V_fem;  cFem0 = femBody.centroids;
areaFem0 = femBody.areas;  NormFem0 = femBody.faceNormals;

%% ============== POSE FOR THE TARGET FRAME ===============================
f = TARGET_FRAME;
Tfem_track = M.Femur.T(:,:,f);
Tpat_track = M.Patella.T(:,:,f);

assert(all(isfinite(Tfem_track(:))) && all(isfinite(Tpat_track(:))), ...
    'Frame %d has tracking dropouts (NaN). Pick a different frame.', f);

wT_anatFem = Tfem_track * trackerT_anat_fem;
wT_anatPat = Tpat_track * trackerT_anat_pat;

Vf_world = transformPoints(V_fem, wT_anatFem);
Vp_world = transformPoints(V_pat, wT_anatPat);

%% ============== COMPUTE CONTACT AT THIS FRAME ===========================
femT_pat = wT_anatFem \ wT_anatPat;
R_fp = femT_pat(1:3,1:3); t_fp = femT_pat(1:3,4)';
Vp_in_fem   = V_pat0   * R_fp' + t_fp;
cPat_in_fem = cPat0    * R_fp' + t_fp;
Npat_in_fem = NormPat0 * R_fp';

patT_fem = wT_anatPat \ wT_anatFem;
R_pf = patT_fem(1:3,1:3); t_pf = patT_fem(1:3,4)';
Vf_in_pat   = V_fem0   * R_pf' + t_pf;
cFem_in_pat = cFem0    * R_pf' + t_pf;
Nfem_in_pat = NormFem0 * R_pf';

slaveA = struct('F',F_pat, 'V',Vp_in_fem, ...
                'centroids',cPat_in_fem, 'areas',areaPat0, ...
                'faceNormals',Npat_in_fem, ...
                'bbox',[min(Vp_in_fem); max(Vp_in_fem)]');
slaveB = struct('F',F_fem, 'V',Vf_in_pat, ...
                'centroids',cFem_in_pat, 'areas',areaFem0, ...
                'faceNormals',Nfem_in_pat, ...
                'bbox',[min(Vf_in_pat); max(Vf_in_pat)]');

resA = computeContactArea_STS_hybrid(femBody, slaveA, tol);
resB = computeContactArea_STS_hybrid(patBody, slaveB, tol);

mPat = resA.contactMask;     % slave was patella
mFem = resB.contactMask;     % slave was femur
A_total = 0.5 * (resA.contactArea + resB.contactArea);

fprintf('\nFrame %d:  contact area = %.2f mm^2  |  femur tris in contact = %d  |  patella tris in contact = %d\n', ...
    f, A_total, nnz(mFem), nnz(mPat));

%% ============== LIFT CONTACT PATCHES PROUD OF SURFACE ===================
Nf_vert    = vertexNormalsFromFV(F_fem, Vf_world);
Np_vert    = vertexNormalsFromFV(F_pat, Vp_world);
Vf_contact = Vf_world + contactLift * Nf_vert;
Vp_contact = Vp_world + contactLift * Np_vert;

%% ============================ FIGURE ====================================
figName = sprintf('PFcontact_frame%04d_tol%.2fmm', f, tol);
fig = figure('Color','w','Position',[80 60 1100 850],'Name',figName, ...
             'Renderer','opengl', 'NumberTitle','off');

ax = axes('Parent', fig, 'Position', [0.06 0.10 0.78 0.84]);
hold(ax,'on'); axis(ax,'equal'); axis(ax,'off');
xlabel(ax,'X (mm)'); ylabel(ax,'Y (mm)'); zlabel(ax,'Z (mm)');

% Bones
patch(ax, 'Faces',F_fem,'Vertices',Vf_world, ...
    'FaceColor',femColor,'EdgeColor','none','FaceAlpha',femAlpha, ...
    'FaceLighting','gouraud','AmbientStrength',0.5,'DiffuseStrength',0.6, ...
    'SpecularStrength',0.2, 'DisplayName','Femur');

patch(ax, 'Faces',F_pat,'Vertices',Vp_world, ...
    'FaceColor',patColor,'EdgeColor','none','FaceAlpha',patAlpha, ...
    'FaceLighting','gouraud','AmbientStrength',0.5,'DiffuseStrength',0.6, ...
    'SpecularStrength',0.2, 'DisplayName','Patella');

% Contact patches
if any(mFem)
    patch(ax, 'Faces',F_fem(mFem,:),'Vertices',Vf_contact, ...
        'FaceColor',contactColor,'EdgeColor','k','LineWidth',0.3, ...
        'FaceAlpha',1.0, 'FaceLighting','none', ...
        'DisplayName','Contact (femur)');
end
if any(mPat)
    patch(ax, 'Faces',F_pat(mPat,:),'Vertices',Vp_contact, ...
        'FaceColor',contactColor,'EdgeColor','k','LineWidth',0.3, ...
        'FaceAlpha',1.0, 'FaceLighting','none', ...
        'DisplayName','Contact (patella)');
end

%% ========= DIGITISATION LANDMARKS + ANATOMICAL FRAMES (ADDED) ==========
% Landmarks are stored in each bone's TRACKER frame, so transform them into
% world coordinates using this frame's tracker pose.
fLm_world = transformPoints([fL_med(:)'; fL_lat(:)'; fL_prox(:)'], Tfem_track);
pLm_world = transformPoints([pL_med(:)'; pL_lat(:)'; pL_dist(:)'; pL_prox(:)'], Tpat_track);

% Femur landmarks (orange) + labels
scatter3(ax, fLm_world(:,1), fLm_world(:,2), fLm_world(:,3), 90, ...
    'MarkerFaceColor',[0.90 0.55 0.10], 'MarkerEdgeColor','k', ...
    'DisplayName','Femur landmarks');
text(ax, fLm_world(:,1), fLm_world(:,2), fLm_world(:,3), ...
    {'  F-med','  F-lat','  F-prox'}, 'Color',[0.55 0.30 0.0], ...
    'FontSize',9, 'FontWeight','bold');

% Patella landmarks (dark blue) + labels
scatter3(ax, pLm_world(:,1), pLm_world(:,2), pLm_world(:,3), 90, ...
    'MarkerFaceColor',[0.10 0.40 0.85], 'MarkerEdgeColor','k', ...
    'DisplayName','Patella landmarks');
text(ax, pLm_world(:,1), pLm_world(:,2), pLm_world(:,3), ...
    {'  P-med','  P-lat','  P-dist','  P-prox'}, 'Color',[0.0 0.20 0.55], ...
    'FontSize',9, 'FontWeight','bold');

% Anatomical coordinate frames (R=x, G=y, B=z); 25 mm axis length
drawFrame(ax, wT_anatFem, 25, 'Femur JCS');
drawFrame(ax, wT_anatPat, 25, 'Patella JCS');

camlight(ax,'headlight');
lighting(ax,'gouraud');
material(ax,'dull');

title(ax, sprintf('Frame %d  |  t = %.2f s  |  A_{contact} = %.1f mm^2  |  tol = %.2f mm', ...
                  f, f/100, A_total, tol), 'FontSize', 12);

rotate3d(ax, 'on');

%% ============================ VIEW BUTTONS ==============================
btnW = 110; btnH = 30; btnX = 970; btnYstart = 780;
btnSpacing = 38;

views = { ...
    'Anterior',      [  0,  0]; ...
    'Posterior',     [180,  0]; ...
    'Lateral',       [ 90,  0]; ...
    'Medial',        [-90,  0]; ...
    'Distal/Axial',  [  0,-90]; ...
    'Proximal',      [  0, 90]; ...
    'Default 3D',    [ 35, 20]  ...
};

for i = 1:size(views,1)
    uicontrol(fig, 'Style','pushbutton', ...
        'String', views{i,1}, ...
        'Position', [btnX, btnYstart - (i-1)*btnSpacing, btnW, btnH], ...
        'Callback', @(src,evt) view(ax, views{i,2}(1), views{i,2}(2)));
end

uicontrol(fig, 'Style','pushbutton', ...
    'String','Save view (300 dpi PNG)', ...
    'BackgroundColor', [0.85 1.0 0.85], ...
    'FontWeight','bold', ...
    'Position', [btnX, btnYstart - size(views,1)*btnSpacing - 10, btnW, btnH], ...
    'Callback', @(src,evt) saveCurrentView(fig, ax, outDir, f, tol));

uicontrol(fig, 'Style','pushbutton', ...
    'String','Toggle femur', ...
    'Position', [btnX, btnYstart - (size(views,1)+1)*btnSpacing - 20, btnW, btnH], ...
    'Callback', @(src,evt) toggleBoneAlpha(ax,'Femur', boneAlphaSolid, boneAlphaTransp));

uicontrol(fig, 'Style','pushbutton', ...
    'String','Toggle patella', ...
    'Position', [btnX, btnYstart - (size(views,1)+2)*btnSpacing - 20, btnW, btnH], ...
    'Callback', @(src,evt) toggleBoneAlpha(ax,'Patella', boneAlphaSolid, boneAlphaTransp));

view(ax, 35, 20);

fprintf('\nFigure is open and interactive.\n');


%% =========================================================================
%% LOCAL CALLBACKS
%% =========================================================================

function drawFrame(ax, T, L, name)
    % Draw an R/G/B triad for the anatomical frame T (4x4) with axis length L.
    o = T(1:3,4);
    x = T(1:3,1); y = T(1:3,2); z = T(1:3,3);
    quiver3(ax, o(1),o(2),o(3), L*x(1),L*x(2),L*x(3), 0, 'r', 'LineWidth',2.5, 'MaxHeadSize',0.6);
    quiver3(ax, o(1),o(2),o(3), L*y(1),L*y(2),L*y(3), 0, 'g', 'LineWidth',2.5, 'MaxHeadSize',0.6);
    quiver3(ax, o(1),o(2),o(3), L*z(1),L*z(2),L*z(3), 0, 'b', 'LineWidth',2.5, 'MaxHeadSize',0.6);
    text(ax, o(1),o(2),o(3), ['  ' name], 'FontSize',9, 'FontWeight','bold', 'Color',[0.2 0.2 0.2]);
end

function saveCurrentView(fig, ax, outDir, frameNum, tol)
    [az, el] = view(ax);
    stamp = datestr(now,'yyyymmdd_HHMMSS');
    fname = sprintf('PFcontact_frame%04d_tol%.2fmm_az%+04d_el%+04d_%s.png', ...
                    frameNum, tol, round(az), round(el), stamp);
    outPath = fullfile(outDir, fname);
    exportgraphics(fig, outPath, 'Resolution', 300, 'BackgroundColor','white');
    fprintf('Saved: %s\n', outPath);
end

function toggleBoneAlpha(ax, boneName, solidAlpha, transpAlpha)
    patches = findobj(ax, 'Type','patch');
    for p = patches'
        nm = get(p,'DisplayName');
        if strcmp(nm, boneName)
            a = get(p,'FaceAlpha');
            if a < 0.7, set(p,'FaceAlpha', solidAlpha);
            else,       set(p,'FaceAlpha', transpAlpha);
            end
        end
    end
end


%% =========================================================================
%% HELPER FUNCTIONS (same as PFcontact_singleFrame_interactive.m)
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

function VN = vertexNormalsFromFV(F, V)
    v1 = V(F(:,1),:); v2 = V(F(:,2),:); v3 = V(F(:,3),:);
    FN = cross(v2 - v1, v3 - v1, 2);
    nV = size(V,1);
    VN = zeros(nV,3);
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