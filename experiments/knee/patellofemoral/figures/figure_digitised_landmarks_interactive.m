% figure_digitised_landmarks_interactive.m
% -------------------------------------------------------------------------
% Interactive, two-panel figure of the digitised landmarks on the femur and
% patella STLs. Each panel can be spun independently with the mouse; press a
% snapshot button to export the CURRENT view to PNG + PDF.
%
% Read-in is identical to animate_kinematics_live.m
% (loadStlMesh / digitiseLandmark / defineBodyFixedFrame_* / readRigidBodyPoses),
% so it runs wherever the animation runs (from the project root).
%
% HOW TO USE
%   1. Run the script. A window opens with Femur (left) and Patella (right).
%   2. Click-drag inside a panel to rotate it. Scroll to zoom.
%   3. Click:
%        "Snapshot femur"   -> saves the femur panel at its current view
%        "Snapshot patella" -> saves the patella panel at its current view
%        "Snapshot both"    -> saves the whole window (both panels) as-is
%   Files land in out_PFcontact/ with a timestamp, so repeated snapshots
%   never overwrite each other.
% -------------------------------------------------------------------------

clear; clc; close all;

%% ============================ SETTINGS ==================================
projectRoot = project_root();
if isempty(projectRoot), projectRoot = pwd; end

% --- specimen: defaulted to MMO-11 ---------------------------------------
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
assert(~isempty(kinDir), 'Could not find the kinematics directory. Edit kinCandidates.');
fprintf('Using kinematics directory: %s\n', kinDir);

modelDir   = fullfile(projectRoot, 'model');
femurStl   = fullfile(modelDir, 'MMO11-FemurModel.stl');
patellaStl = fullfile(modelDir, 'MMO11-PatellaModel.stl');

stem = 'MMO-11_2024_10_29_104837';
%MMO-11 (prox,med,lat / med,lat,dist,prox / motion) = (001,002,005,004,007,008,009,015)%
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
frameForFigure  = 1;       % first valid frame at/after this is used

% --- style ---------------------------------------------------------------
showTriads = true;
showAxes   = false;        % false = clean; true = mm axes visible
boneAlpha  = 0.30;
femColor   = [0.92 0.88 0.78];
patColor   = [0.55 0.78 0.96];
viewAngle  = [35 20];
labelFont  = 18;       % landmark label size — raise/lower to taste

outDir = fullfile(projectRoot, 'out_PFcontact');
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

fprintf('\n--- Inter-landmark distances ---\n');
fprintf('  Femur  medial-lateral : %5.1f mm   (adult epicondylar width ~75-95 mm)\n', norm(fL_med-fL_lat));
fprintf('  Patella medial-lateral: %5.1f mm   (adult patella width ~50-57 mm)\n',     norm(pL_med-pL_lat));
fprintf('  Patella prox-distal   : %5.1f mm   (adult patella height ~38-45 mm)\n',    norm(pL_prox-pL_dist));

%% ============== BUILD BODY-FIXED FRAMES =================================
[trackerT_anat_fem, ~] = defineBodyFixedFrameFemur_v2( ...
    fL_med(:)', fL_lat(:)', fL_prox(:)', right_knee);
[trackerT_anat_pat, ~] = defineBodyFixedFramePatella_4points( ...
    pL_med(:)', pL_lat(:)', pL_dist(:)', pL_prox(:)', right_knee);

%% ========================== LOAD MOTION TRIAL ===========================
fprintf('\n== Loading motion trial %s ==\n', fid_motion);
M = readRigidBodyPoses(fullfile(kinDir, sprintf('%s_%s_6d.csv', stem, fid_motion)));
nFrames = size(M.Femur.T, 3);
f = [];
for ff = max(1,frameForFigure):nFrames
    Tf = M.Femur.T(:,:,ff); Tp = M.Patella.T(:,:,ff);
    if all(isfinite(Tf(:))) && all(isfinite(Tp(:))), f = ff; break; end
end
assert(~isempty(f), 'No valid frame found from frame %d onward.', frameForFigure);
fprintf('  Using frame %d of %d.\n', f, nFrames);

%% ===================== PLACE BONES + LANDMARKS ==========================
Tfem_track = M.Femur.T(:,:,f);
Tpat_track = M.Patella.T(:,:,f);
wT_anatFem = Tfem_track * trackerT_anat_fem;
wT_anatPat = Tpat_track * trackerT_anat_pat;

V_fem_w = transformPoints(V_fem, wT_anatFem);
V_pat_w = transformPoints(V_pat, wT_anatPat);

toW = @(T,L) (T * [L(:);1]);
femPts = [toW(Tfem_track,fL_prox), toW(Tfem_track,fL_med), toW(Tfem_track,fL_lat)]';
femPts = femPts(:,1:3);
patPts = [toW(Tpat_track,pL_med), toW(Tpat_track,pL_lat), ...
          toW(Tpat_track,pL_dist), toW(Tpat_track,pL_prox)]';
patPts = patPts(:,1:3);
femNames = {'FPB (prox)','FMB (med)','FLB (lat)'};
patNames = {'PGM (med)','PGL (lat)','PGD (dist)','PGP (prox)'};

%% =============================== FIGURE ================================
fig = figure('Color','w','Position',[60 80 1450 760], ...
             'Name','Digitised landmarks (drag to rotate, then snapshot)');

ax1 = axes(fig,'Position',[0.04 0.16 0.44 0.78]);
drawBonePanel(ax1, F_fem, V_fem_w, femColor, boneAlpha, femPts, femNames, ...
              'r', labelFont, wT_anatFem, showTriads, showAxes, viewAngle, 'Femur');

ax2 = axes(fig,'Position',[0.52 0.16 0.44 0.78]);
drawBonePanel(ax2, F_pat, V_pat_w, patColor, boneAlpha, patPts, patNames, ...
              'm', labelFont, wT_anatPat, showTriads, showAxes, viewAngle, 'Patella');

% Enable interactive rotation on both panels
rotate3d(fig, 'on');

% --- snapshot buttons ----------------------------------------------------
uicontrol(fig,'Style','pushbutton','String','Snapshot femur', ...
    'Units','normalized','Position',[0.10 0.03 0.16 0.07], 'FontSize',11, ...
    'Callback', @(~,~) snapAxis(ax1, 'femur', outDir));
uicontrol(fig,'Style','pushbutton','String','Snapshot patella', ...
    'Units','normalized','Position',[0.42 0.03 0.16 0.07], 'FontSize',11, ...
    'Callback', @(~,~) snapAxis(ax2, 'patella', outDir));
uicontrol(fig,'Style','pushbutton','String','Snapshot both', ...
    'Units','normalized','Position',[0.74 0.03 0.16 0.07], 'FontSize',11, ...
    'Callback', @(~,~) snapBoth(fig, outDir));

fprintf('\nReady. Drag inside a panel to rotate, then use the snapshot buttons.\n');

%% ============================= HELPERS =================================
function drawBonePanel(ax, F, V, col, a, pts, names, ptCol, fs, T, triad, axesOn, vw, name)
    patch(ax,'Faces',F,'Vertices',V,'FaceColor',col,'EdgeColor','none', ...
          'FaceAlpha',a,'FaceLighting','gouraud'); hold(ax,'on');
    scatter3(ax,pts(:,1),pts(:,2),pts(:,3),95,ptCol,'filled', ...
             'MarkerEdgeColor','k','LineWidth',0.75);
    for i = 1:size(pts,1)
        text(ax, pts(i,1)+3, pts(i,2), pts(i,3)+3, names{i}, ...
             'FontSize',fs,'FontWeight','bold','Color','k','Interpreter','none', ...
             'BackgroundColor',[1 1 1 0.6],'Margin',1);
    end
    if triad, drawTriadLocal(ax, T, 0.6*range(pts(:,1))/2 + 20); end
    axis(ax,'equal'); view(ax,vw);
    camlight(ax,'headlight'); lighting(ax,'gouraud'); material(ax,'dull');
    if axesOn
        grid(ax,'on'); box(ax,'off');
        xlabel(ax,'X (mm)'); ylabel(ax,'Y (mm)'); zlabel(ax,'Z (mm)');
    else
        axis(ax,'off');
    end
end

function snapAxis(ax, tag, outDir)
    stamp = datestr(now,'yyyymmdd_HHMMSSFFF');
    png = fullfile(outDir, sprintf('landmark_%s_%s.png', tag, stamp));
    pdf = fullfile(outDir, sprintf('landmark_%s_%s.pdf', tag, stamp));
    try
        exportgraphics(ax, png, 'Resolution', 300);
        exportgraphics(ax, pdf, 'ContentType','vector');
        fprintf('Saved %s view:\n  %s\n  %s\n', tag, png, pdf);
    catch
        fprintf('exportgraphics failed for %s; need MATLAB R2020a+.\n', tag);
    end
end

function snapBoth(fig, outDir)
    btns = findobj(fig, 'Style','pushbutton');
    set(btns, 'Visible','off');           % keep buttons out of the image
    drawnow;
    stamp = datestr(now,'yyyymmdd_HHMMSSFFF');
    png = fullfile(outDir, sprintf('landmark_both_%s.png', stamp));
    pdf = fullfile(outDir, sprintf('landmark_both_%s.pdf', stamp));
    try
        exportgraphics(fig, png, 'Resolution', 300);
        exportgraphics(fig, pdf, 'ContentType','vector');
        fprintf('Saved both-panel view:\n  %s\n  %s\n', png, pdf);
    catch
        fprintf('exportgraphics failed; need MATLAB R2020a+.\n');
    end
    set(btns, 'Visible','on');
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

function drawTriadLocal(ax, T, len)
    o = T(1:3,4); R = T(1:3,1:3); cols = {'r','g','b'};
    for k = 1:3
        d = R(:,k)*len;
        quiver3(ax,o(1),o(2),o(3),d(1),d(2),d(3),0,cols{k}, ...
                'LineWidth',2,'MaxHeadSize',0.5);
    end
end