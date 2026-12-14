% compute_contactArea_multiSpecimen.m
% -------------------------------------------------------------------------
% Compute per-frame patellofemoral contact area for MMO-09, MMO-10, MMO-11
% at tol = 1.5 mm. 20 evenly-spaced frames per specimen between minFrame
% and maxFrame (the static range maps linearly to 0 deg -> 120 deg flexion).
%
% Frame ranges per specimen:
%   MMO-09: 1   -> 201   (full trial, 0 deg at frame 1)
%   MMO-10: 250 -> 801   (static lead-in for frames 1..249, ignored)
%   MMO-11: 1   -> 251
%
% Outputs:
%   - One per-specimen CSV (frame, flexion_deg, A_mm2)
%   - One combined long-format CSV including a "MEAN" row per flexion bin
%   - Overlay plot: contact area vs flexion, 3 specimens + average line
% -------------------------------------------------------------------------

clear; clc; close all;

%% ============================ SETTINGS ==================================
projectRoot = project_root();
if isempty(projectRoot), projectRoot = pwd; end

modelDir = fullfile(projectRoot, 'model');
outDir   = fullfile(projectRoot, 'out_PFcontact');
if ~exist(outDir,'dir'), mkdir(outDir); end
stamp = datestr(now,'yyyymmdd_HHMMSS');

% Global parameters
tol             = 1.5;          % mm proximity tolerance
maxFlexionDeg   = 120;
nSamples        = 20;           % evenly-spaced frames per specimen
right_knee      = false;
stylusTipOffset = [0 0 0];

% Per-specimen config -----------------------------------------------------
% minFrame is the frame where flexion = 0 deg (the motion starts);
% maxFrame is the frame where flexion = 120 deg.
specimens = { ...
    struct( ...
        'name',          'MMO-09', ...
        'kinSubdirs',    {{ '9.MMO09', 'MMO-09_2025_01_23_154551' }}, ...
        'femurStl',      'MMO09_FemurModel_Coordinate.stl', ...
        'patellaStl',    'MMO09_PatellaModel.stl', ...
        'stem',          'MMO-09_2025_01_23_154551', ...
        'fid_femur_prox','128', ...
        'fid_femur_med', '129', ...
        'fid_femur_lat', '133', ...
        'fid_pat_med',   '131', ...
        'fid_pat_lat',   '135', ...
        'fid_pat_dist',  '137', ...
        'fid_pat_prox',  '136', ...
        'fid_motion',    '144', ...
        'minFrame',      1,   ...
        'maxFrame',      201  ...
    ), ...
    struct( ...
        'name',          'MMO-10', ...
        'kinSubdirs',    {{ '10.MMO10', 'MMO-10_2024_10_17_105748' }}, ...
        'femurStl',      'MMO10_FemurModel_Coordinate.stl', ...
        'patellaStl',    'MMO10_PatellaModel.stl', ...
        'stem',          'MMO-10_2024_10_17_105748', ...
        'fid_femur_prox','001', ...
        'fid_femur_med', '002', ...
        'fid_femur_lat', '003', ...
        'fid_pat_med',   '009', ...
        'fid_pat_lat',   '007', ...
        'fid_pat_dist',  '012', ...
        'fid_pat_prox',  '011', ...
        'fid_motion',    '019', ...
        'minFrame',      250, ...   % static lead-in ends here
        'maxFrame',      801  ...
    ), ...
    struct( ...
        'name',          'MMO-11', ...
        'kinSubdirs',    {{ '11.MMO11', 'MMO-11_2024_10_29_104837' }}, ...
        'femurStl',      'MMO11-FemurModel.stl', ...
        'patellaStl',    'MMO11-PatellaModel.stl', ...
        'stem',          'MMO-11_2024_10_29_104837', ...
        'fid_femur_prox','001', ...
        'fid_femur_med', '002', ...
        'fid_femur_lat', '005', ...
        'fid_pat_med',   '004', ...
        'fid_pat_lat',   '007', ...
        'fid_pat_dist',  '008', ...
        'fid_pat_prox',  '009', ...
        'fid_motion',    '015', ...
        'minFrame',      1,   ...
        'maxFrame',      251  ...
    ) ...
};

%% ============================ LOOP ======================================
combinedRows  = {};
allFlexions   = cell(numel(specimens),1);
allAreas      = cell(numel(specimens),1);
allNames      = cell(numel(specimens),1);

for sIdx = 1:numel(specimens)
    s = specimens{sIdx};
    fprintf('\n========================================================\n');
    fprintf(' Specimen %d / %d: %s  tol=%.2f mm  frames=[%d, %d]  nSamples=%d\n', ...
        sIdx, numel(specimens), s.name, tol, s.minFrame, s.maxFrame, nSamples);
    fprintf('========================================================\n');

    % --- resolve kinematics directory ---
    kinDir = '';
    kinCandidates = {};
    for kk = 1:numel(s.kinSubdirs)
        kinCandidates{end+1} = fullfile(projectRoot, 'data', s.kinSubdirs{kk}); %#ok<SAGROW>
    end
    kinCandidates{end+1} = fullfile(projectRoot, 'kinematics_data',    s.stem);
    kinCandidates{end+1} = fullfile(projectRoot, 'kinematics_data_v2', s.stem);
    kinCandidates{end+1} = fullfile(projectRoot, s.stem);
    for k = 1:numel(kinCandidates)
        if exist(kinCandidates{k},'dir')==7, kinDir = kinCandidates{k}; break; end
    end
    if isempty(kinDir)
        warning('Could not locate kinematics dir for %s. Tried:\n  %s', ...
            s.name, strjoin(kinCandidates, sprintf('\n  ')));
        continue;
    end
    fprintf('  kinDir   : %s\n', kinDir);

    femurStl   = fullfile(modelDir, s.femurStl);
    patellaStl = fullfile(modelDir, s.patellaStl);
    if exist(femurStl,'file')~=2
        warning('Femur STL missing for %s: %s', s.name, femurStl); continue;
    end
    if exist(patellaStl,'file')~=2
        warning('Patella STL missing for %s: %s', s.name, patellaStl); continue;
    end
    fprintf('  femur    : %s\n', femurStl);
    fprintf('  patella  : %s\n', patellaStl);

    try
        out = processSpecimen(s, kinDir, femurStl, patellaStl, ...
                              tol, maxFlexionDeg, nSamples, ...
                              right_knee, stylusTipOffset, outDir, stamp);
        combinedRows = [combinedRows; out.rows]; %#ok<AGROW>
        allFlexions{sIdx} = out.flexionAngle;
        allAreas{sIdx}    = out.A_contact;
        allNames{sIdx}    = s.name;
    catch ME
        warning('Specimen %s failed: %s', s.name, ME.message);
        fprintf(2, '%s\n', getReport(ME, 'extended', 'hyperlinks','off'));
    end
end

%% ============================ AVERAGE ROW ===============================
% All specimens are sampled at the same 20 flexion angles (linspace
% 0..120, 20 points), so we can stack them as columns and take the mean
% across specimens at each flexion bin.
validIdx = find(~cellfun(@isempty, allAreas));
nValid   = numel(validIdx);

avgFlexion = []; avgArea = []; avgStd = [];
if nValid >= 1
    % Reference flexion axis taken from the first valid specimen (all match)
    avgFlexion = allFlexions{validIdx(1)};
    nPts = numel(avgFlexion);

    % Confirm all specimens have the same length and same flexion axis,
    % otherwise interpolate to the reference axis.
    areaMatrix = nan(nPts, nValid);
    for j = 1:nValid
        sIdx = validIdx(j);
        f = allFlexions{sIdx};
        a = allAreas{sIdx};
        if numel(f) == nPts && all(abs(f - avgFlexion) < 1e-6)
            areaMatrix(:, j) = a;
        else
            % Defensive fallback: interpolate to the reference axis
            areaMatrix(:, j) = interp1(f, a, avgFlexion, 'linear', NaN);
        end
    end
    avgArea = mean(areaMatrix, 2, 'omitnan');
    avgStd  = std(areaMatrix, 0, 2, 'omitnan');

    % Append MEAN rows to the combined CSV
    for k = 1:nPts
        combinedRows(end+1, :) = {'MEAN', NaN, avgFlexion(k), avgArea(k)}; %#ok<AGROW>
    end
end

%% ============================ COMBINED CSV ==============================
if isempty(combinedRows)
    error('No specimens produced any data. Nothing to write.');
end
T = cell2table(combinedRows, ...
    'VariableNames', {'specimen','frame','flexion_deg','A_mm2'});
combinedCsv = fullfile(outDir, sprintf('PFcontact_combined_tol%.2fmm_%s.csv', tol, stamp));
writetable(T, combinedCsv);
fprintf('\nCombined CSV written: %s\n', combinedCsv);
fprintf('  rows = %d  (specimens: %s)\n', height(T), ...
    strjoin(unique(string(T.specimen))', ', '));

%% ============================ OVERLAY PLOT ==============================
fig = figure('Color','w','Position',[100 100 1100 650]);
hold on; grid on; box on;
colors  = lines(numel(specimens));
markers = {'o','s','^'};

% Per-specimen lines
for sIdx = 1:numel(specimens)
    if isempty(allAreas{sIdx}), continue; end
    plot(allFlexions{sIdx}, allAreas{sIdx}, ...
        '-', 'Marker', markers{min(sIdx, numel(markers))}, ...
        'LineWidth', 1.6, 'MarkerSize', 6, ...
        'Color', colors(sIdx,:), 'MarkerFaceColor', colors(sIdx,:), ...
        'DisplayName', allNames{sIdx});
end

% Average line (only if at least one specimen ran)
if ~isempty(avgArea)
    plot(avgFlexion, avgArea, ...
        '--', 'Marker', 'd', 'LineWidth', 3.0, 'MarkerSize', 9, ...
        'Color', [0 0 0], 'MarkerFaceColor', [0.3 0.3 0.3], ...
        'DisplayName', sprintf('MEAN of %d specimens', nValid));
end

xlabel('Knee flexion (deg)');
ylabel('Contact area (mm^2)');
title(sprintf('PF contact area vs flexion   |   tol = %.2f mm   |   %d samples per specimen', ...
    tol, nSamples));
xlim([0 maxFlexionDeg]);
legend('Location','best','Interpreter','none');

overlayPng = fullfile(outDir, sprintf('PFcontact_overlay_tol%.2fmm_%s.png', tol, stamp));
exportgraphics(fig, overlayPng, 'Resolution', 200);
fprintf('Overlay plot written: %s\n', overlayPng);


%% =========================================================================
%% Per-specimen worker
%% =========================================================================
function out = processSpecimen(s, kinDir, femurStl, patellaStl, ...
                               tol, maxFlexionDeg, nSamples, ...
                               right_knee, stylusTipOffset, outDir, stamp)

    [F_fem, V_fem] = loadStlMesh(femurStl,   'femur');
    [F_pat, V_pat] = loadStlMesh(patellaStl, 'patella');

    fL_med  = digitiseLandmark(kinDir, s.stem, s.fid_femur_med,  'Femur',   stylusTipOffset);
    fL_lat  = digitiseLandmark(kinDir, s.stem, s.fid_femur_lat,  'Femur',   stylusTipOffset);
    fL_prox = digitiseLandmark(kinDir, s.stem, s.fid_femur_prox, 'Femur',   stylusTipOffset);
    pL_med  = digitiseLandmark(kinDir, s.stem, s.fid_pat_med,    'Patella', stylusTipOffset);
    pL_lat  = digitiseLandmark(kinDir, s.stem, s.fid_pat_lat,    'Patella', stylusTipOffset);
    pL_dist = digitiseLandmark(kinDir, s.stem, s.fid_pat_dist,   'Patella', stylusTipOffset);
    pL_prox = digitiseLandmark(kinDir, s.stem, s.fid_pat_prox,   'Patella', stylusTipOffset);

    [trackerT_anat_fem, ~] = defineBodyFixedFrameFemur_v2( ...
        fL_med(:)', fL_lat(:)', fL_prox(:)', right_knee);
    [trackerT_anat_pat, ~] = defineBodyFixedFramePatella_4points( ...
        pL_med(:)', pL_lat(:)', pL_dist(:)', pL_prox(:)', right_knee);

    motionCsv = fullfile(kinDir, sprintf('%s_%s_6d.csv', s.stem, s.fid_motion));
    assert(exist(motionCsv,'file')==2, 'Motion CSV not found: %s', motionCsv);
    M = readRigidBodyPoses(motionCsv);
    nFrames = size(M.Femur.T, 3);

    fStart = max(1, s.minFrame);
    fEnd   = min(nFrames, s.maxFrame);
    assert(fEnd > fStart, '%s: maxFrame <= minFrame (or beyond trial length).', s.name);

    % --- 20 evenly-spaced frame indices in [minFrame, maxFrame] ---
    frameIdx = unique(round(linspace(fStart, fEnd, nSamples)));
    nA = numel(frameIdx);
    fprintf('  frames in trial : %d (motion range = [%d, %d])\n', nFrames, fStart, fEnd);
    fprintf('  sampling %d frames: %s\n', nA, mat2str(frameIdx(:)'));

    % Linear: 0 deg at minFrame, maxFlexionDeg at maxFrame
    degPerFrame  = maxFlexionDeg / max(fEnd - fStart, 1);
    flexionAngle = (frameIdx(:) - fStart) * degPerFrame;
    fprintf('  flexion mapping : %.4f deg/frame (0 deg at frame %d, %.0f deg at frame %d)\n', ...
        degPerFrame, fStart, maxFlexionDeg, fEnd);

    % --- bodies + KD-trees ---
    femBody = buildBodyStruct(F_fem, V_fem);
    femBody.faceNormals = faceNormalsFromFV(F_fem, V_fem);
    femBody.kdtreeFaces = KDTreeSearcher(femBody.centroids);
    femBody.bbox        = [min(V_fem); max(V_fem)]';

    patBody = buildBodyStruct(F_pat, V_pat);
    patBody.faceNormals = faceNormalsFromFV(F_pat, V_pat);
    patBody.kdtreeFaces = KDTreeSearcher(patBody.centroids);
    patBody.bbox        = [min(V_pat); max(V_pat)]';

    V_pat0 = V_pat; cPat0 = patBody.centroids;
    areaPat0 = patBody.areas; NormPat0 = patBody.faceNormals;
    V_fem0 = V_fem; cFem0 = femBody.centroids;
    areaFem0 = femBody.areas; NormFem0 = femBody.faceNormals;

    A_contact = nan(nA, 1);
    tStart = tic;
    for k = 1:nA
        f = frameIdx(k);
        Tfem_track = M.Femur.T(:,:,f);
        Tpat_track = M.Patella.T(:,:,f);
        if any(~isfinite(Tfem_track(:))) || any(~isfinite(Tpat_track(:)))
            continue;
        end

        wT_anatFem = Tfem_track * trackerT_anat_fem;
        wT_anatPat = Tpat_track * trackerT_anat_pat;

        femT_pat = wT_anatFem \ wT_anatPat;
        R_fp = femT_pat(1:3,1:3); t_fp = femT_pat(1:3,4)';
        Vp_in_fem    = V_pat0   * R_fp' + t_fp;
        cPat_in_fem  = cPat0    * R_fp' + t_fp;
        Npat_in_fem  = NormPat0 * R_fp';

        patT_fem = wT_anatPat \ wT_anatFem;
        R_pf = patT_fem(1:3,1:3); t_pf = patT_fem(1:3,4)';
        Vf_in_pat    = V_fem0   * R_pf' + t_pf;
        cFem_in_pat  = cFem0    * R_pf' + t_pf;
        Nfem_in_pat  = NormFem0 * R_pf';

        slaveA = struct('F',F_pat, 'V',Vp_in_fem, ...
                        'centroids',cPat_in_fem, 'areas',areaPat0, ...
                        'faceNormals',Npat_in_fem, ...
                        'bbox',[min(Vp_in_fem); max(Vp_in_fem)]');
        slaveB = struct('F',F_fem, 'V',Vf_in_pat, ...
                        'centroids',cFem_in_pat, 'areas',areaFem0, ...
                        'faceNormals',Nfem_in_pat, ...
                        'bbox',[min(Vf_in_pat); max(Vf_in_pat)]');

        try
            resA = computeContactArea_STS_hybrid(femBody, slaveA, tol);
            resB = computeContactArea_STS_hybrid(patBody, slaveB, tol);
            A_contact(k) = 0.5 * (resA.contactArea + resB.contactArea);
        catch ME
            warning('Contact calc failed at frame %d: %s', k, ME.message);
        end

        fprintf('    sample %2d/%2d  frame %4d  flex=%6.2f deg  A=%7.2f mm^2  (%.1fs)\n', ...
            k, nA, f, flexionAngle(k), A_contact(k), toc(tStart));
    end

    perSpecCsv = fullfile(outDir, ...
        sprintf('PFcontact_%s_tol%.2fmm_%s.csv', s.name, tol, stamp));
    writetable(table(frameIdx(:), flexionAngle, A_contact, ...
                     'VariableNames', {'frame','flexion_deg','A_mm2'}), ...
               perSpecCsv);
    fprintf('  per-specimen CSV: %s\n', perSpecCsv);

    rows = cell(nA, 4);
    for k = 1:nA
        rows{k,1} = s.name;
        rows{k,2} = frameIdx(k);
        rows{k,3} = flexionAngle(k);
        rows{k,4} = A_contact(k);
    end

    out.rows = rows;
    out.flexionAngle = flexionAngle;
    out.A_contact    = A_contact;
end

%% =========================================================================
%% Helpers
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