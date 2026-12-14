% PFcontact_heatmap.m
% -------------------------------------------------------------------------
% Aggregate patellofemoral contact across all valid frames of the motion
% trial, then render two interactive 3D figures (one for the femur, one for
% the patella) coloured by % of frames each face was in contact.
%
% Each figure has:
%   - free rotation (rotate3d on)
%   - anatomical view-preset buttons
%   - a "Save view (300 dpi PNG)" button
%   - a colourbar showing the contact-frequency scale
%
% Heatmap data also saved per-bone as a CSV so you can re-plot later
% without re-running the contact loop.
%
% Same helpers / configuration as PFcontact_singleFrame_interactive.m.
% -------------------------------------------------------------------------

clear; clc; close all;

%% ============================ SETTINGS ==================================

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
tol = 2.0;

% --- frame stride: 1 for full resolution; >1 to speed up ---
frameStride = 5;

% --- max frame cap: [] for no cap, or set to a frame number to stop early ---
%     (useful e.g. to process only the forward flexion stroke before the
%     contact-loss region, or to skip a noisy tail of the trial)
maxFrame = 300;

% --- visual style ---
inactiveColor = [0.85 0.85 0.85];      % faces never in contact
cmapName      = 'hot';                 % 'hot', 'parula', 'turbo', 'jet'
cmapInvert    = true;                  % invert so high % is dark/red end

% --- output ---
outDir = fullfile(projectRoot, 'out_PFcontact', 'heatmap');
if ~exist(outDir,'dir'), mkdir(outDir); end
stamp = datestr(now,'yyyymmdd_HHMMSS');

%% ============================ LOAD STLS =================================
fprintf('\n== Loading STLs ==\n');
[F_fem, V_fem] = loadStlMesh(femurStl,   'femur');
[F_pat, V_pat] = loadStlMesh(patellaStl, 'patella');
nF_fem = size(F_fem,1);
nF_pat = size(F_pat,1);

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
    fprintf('  Max-frame cap applied: processing up to frame %d of %d.\n', nFramesUsed, nFrames);
else
    nFramesUsed = nFrames;
end
frameIdx = 1:frameStride:nFramesUsed;
nA = numel(frameIdx);
fprintf('  %d total frames, processing %d (stride %d).\n', nFrames, nA, frameStride);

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

%% ============== AGGREGATION LOOP ========================================
fprintf('\n== Computing contact masks across all frames ==\n');
contactCount_fem = zeros(nF_fem, 1);    % per-face frame-count in contact
contactCount_pat = zeros(nF_pat, 1);
validFrames = 0;

tic;
for k = 1:nA
    f = frameIdx(k);

    Tfem_track = M.Femur.T(:,:,f);
    Tpat_track = M.Patella.T(:,:,f);

    if any(~isfinite(Tfem_track(:))) || any(~isfinite(Tpat_track(:)))
        continue;
    end

    wT_anatFem = Tfem_track * trackerT_anat_fem;
    wT_anatPat = Tpat_track * trackerT_anat_pat;

    % patella expressed in femur body frame
    femT_pat = wT_anatFem \ wT_anatPat;
    R_fp = femT_pat(1:3,1:3); t_fp = femT_pat(1:3,4)';
    Vp_in_fem   = V_pat0   * R_fp' + t_fp;
    cPat_in_fem = cPat0    * R_fp' + t_fp;
    Npat_in_fem = NormPat0 * R_fp';

    % femur expressed in patella body frame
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

    try
        resA = computeContactArea_STS_hybrid(femBody, slaveA, tol);   % mask on patella
        resB = computeContactArea_STS_hybrid(patBody, slaveB, tol);   % mask on femur

        if ~isempty(resA.contactMask)
            contactCount_pat = contactCount_pat + double(resA.contactMask(:));
        end
        if ~isempty(resB.contactMask)
            contactCount_fem = contactCount_fem + double(resB.contactMask(:));
        end
        validFrames = validFrames + 1;
    catch ME
        warning('Frame %d failed: %s', f, ME.message);
    end

    if mod(k, max(1,round(nA/10)))==0 || k==nA
        fprintf('  frame %d/%d  (valid frames so far: %d, elapsed %.1fs)\n', ...
                k, nA, validFrames, toc);
    end
end

assert(validFrames > 0, 'No valid frames processed - check tracking data.');
fprintf('\nAggregation complete. Valid frames: %d / %d.\n', validFrames, nA);

%% ============== CONVERT TO PERCENTAGES ==================================
pct_fem = 100 * contactCount_fem / validFrames;
pct_pat = 100 * contactCount_pat / validFrames;

fprintf('\nFemur:   %d faces ever in contact (%.1f%% of total)\n', ...
    nnz(pct_fem > 0), 100*nnz(pct_fem > 0)/nF_fem);
fprintf('Patella: %d faces ever in contact (%.1f%% of total)\n', ...
    nnz(pct_pat > 0), 100*nnz(pct_pat > 0)/nF_pat);

%% ============== SAVE HEATMAP DATA AS CSV ================================
femTable = table( (1:nF_fem)', contactCount_fem, pct_fem, areaFem0, ...
    'VariableNames', {'face_id','frames_in_contact','contact_pct','face_area_mm2'});
patTable = table( (1:nF_pat)', contactCount_pat, pct_pat, areaPat0, ...
    'VariableNames', {'face_id','frames_in_contact','contact_pct','face_area_mm2'});

femCsv = fullfile(outDir, sprintf('heatmap_femur_%s_%s.csv', fid_motion, stamp));
patCsv = fullfile(outDir, sprintf('heatmap_patella_%s_%s.csv', fid_motion, stamp));
writetable(femTable, femCsv);
writetable(patTable, patCsv);
fprintf('Saved: %s\n', femCsv);
fprintf('Saved: %s\n', patCsv);

%% ============== BUILD FIGURES ===========================================
% Two interactive figures, one per bone, in their own body frames.
% Heatmap is plotted in body frame (not world frame) because that's what
% makes anatomical sense - we're showing "where on THIS bone does contact
% occur", regardless of where it sits in the lab.

% --- FEMUR ---
buildHeatmapFigure(F_fem, V_fem, pct_fem, ...
    'Femur', cmapName, cmapInvert, inactiveColor, ...
    fid_motion, tol, validFrames, outDir);

% --- PATELLA ---
buildHeatmapFigure(F_pat, V_pat, pct_pat, ...
    'Patella', cmapName, cmapInvert, inactiveColor, ...
    fid_motion, tol, validFrames, outDir);

fprintf('\nTwo interactive figures open. Use buttons to snap to views and save.\n');
fprintf('Output folder: %s\n\n', outDir);


%% =========================================================================
%% LOCAL FUNCTIONS
%% =========================================================================

function buildHeatmapFigure(F, V, pct, boneName, cmapName, cmapInvert, ...
                            inactiveColor, trialId, tol, validFrames, outDir)

    figName = sprintf('Heatmap_%s_trial%s_tol%.2fmm', boneName, trialId, tol);
    fig = figure('Color','w','Position',[80 60 1100 850],'Name',figName, ...
                 'Renderer','opengl', 'NumberTitle','off');

    ax = axes('Parent', fig, 'Position', [0.06 0.10 0.78 0.84]);
    hold(ax,'on'); axis(ax,'equal'); grid(ax,'on'); box(ax,'on');
    xlabel(ax,'X (mm)'); ylabel(ax,'Y (mm)'); zlabel(ax,'Z (mm)');

    % --- build face colour array ---
    cmap = feval(cmapName, 256);
    if cmapInvert, cmap = flipud(cmap); end

    pctMax = max(pct);
    if pctMax <= 0
        % No contact anywhere
        faceColors = repmat(inactiveColor, size(F,1), 1);
        warning('No faces ever in contact on %s. Showing grey only.', boneName);
    else
        % Normalise to [0,1] over [0, pctMax], faces with 0% stay grey.
        normPct = pct / pctMax;
        idx = max(1, ceil(normPct * 256));
        idx(pct <= 0) = NaN;       % mark "never" faces
        faceColors = zeros(size(F,1), 3);
        active = ~isnan(idx);
        faceColors(active, :) = cmap(idx(active), :);
        faceColors(~active, :) = repmat(inactiveColor, nnz(~active), 1);
    end

    patch(ax, 'Faces',F, 'Vertices',V, ...
        'FaceVertexCData', faceColors, ...
        'FaceColor','flat', 'EdgeColor','none', ...
        'FaceLighting','gouraud', ...
        'AmbientStrength',0.5, 'DiffuseStrength',0.6, 'SpecularStrength',0.2);

    camlight(ax,'headlight');
    lighting(ax,'gouraud');
    material(ax,'dull');

    % --- colourbar (manual, since FaceVertexCData is RGB not scalar) ---
    colormap(ax, cmap);
    if pctMax > 0
        caxis(ax, [0 pctMax]);
        cb = colorbar(ax, 'eastoutside');
        cb.Label.String = '% of valid frames in contact';
        cb.Label.FontSize = 11;
    end

    title(ax, sprintf('%s contact-frequency heatmap  |  trial %s  |  tol %.2f mm  |  N_{frames} = %d  |  max = %.1f%%', ...
        boneName, trialId, tol, validFrames, pctMax), 'FontSize', 11);

    rotate3d(ax, 'on');
    view(ax, 35, 20);

    % --- view-preset buttons ---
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

    % --- save current view ---
    uicontrol(fig, 'Style','pushbutton', ...
        'String','Save view (300 dpi PNG)', ...
        'BackgroundColor', [0.85 1.0 0.85], ...
        'FontWeight','bold', ...
        'Position', [btnX, btnYstart - size(views,1)*btnSpacing - 10, btnW, btnH], ...
        'Callback', @(src,evt) saveCurrentView(fig, ax, outDir, boneName, trialId, tol));
end

function saveCurrentView(fig, ax, outDir, boneName, trialId, tol)
    [az, el] = view(ax);
    stamp = datestr(now,'yyyymmdd_HHMMSS');
    fname = sprintf('Heatmap_%s_trial%s_tol%.2fmm_az%+04d_el%+04d_%s.png', ...
                    boneName, trialId, tol, round(az), round(el), stamp);
    outPath = fullfile(outDir, fname);
    exportgraphics(fig, outPath, 'Resolution', 300, 'BackgroundColor','white');
    fprintf('Saved: %s\n', outPath);
end


%% =========================================================================
%% HELPER FUNCTIONS (same as other scripts)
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
