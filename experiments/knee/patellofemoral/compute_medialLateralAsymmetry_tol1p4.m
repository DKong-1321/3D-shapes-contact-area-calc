% compute_medialLateralAsymmetry_multiSpecimen.m
% -------------------------------------------------------------------------
% Medial-lateral patellofemoral contact-patch asymmetry across MMO-09,
% MMO-10, MMO-11 at tol = 1.4 mm. 20 evenly-spaced frames per specimen,
% same frame-sampling layout as compute_contactArea_multiSpecimen.m.
%
% For each (specimen, frame):
%   - load landmarks, build anatomical frames, transform STLs to world
%   - compute contact area on the femur-as-master, patella-as-slave pair
%   - extract the femur G-S axis k (mediolateral) from wT_anatFem
%   - call computeMedialLateralAsymmetry to get A_med, A_lat, AI
%
% Outputs:
%   - Per-specimen CSV: frame, flexion_deg, A_med, A_lat, A_tot, AI
%   - Combined long-format CSV: specimen, frame, flexion_deg, A_med, ...
%   - Per-specimen AI-vs-flexion plot
%   - Overlay plot: AI vs flexion, all 3 specimens, plus mean line
% -------------------------------------------------------------------------

clear; clc; close all;

%% =========================== USER SETTINGS ============================
projectRoot = project_root();
if isempty(projectRoot), projectRoot = pwd; end

modelDir = fullfile(projectRoot, 'model');
outDir   = fullfile(projectRoot, 'out_PFcontact');
if ~exist(outDir,'dir'), mkdir(outDir); end
stamp = datestr(now,'yyyymmdd_HHMMSS');

tol             = 1.5;
maxFlexionDeg   = 120;
nSamples        = 20;
isRightKnee     = true;       % flip if any specimens are left knees
right_knee      = false;       % for buildBodyFixedFrame helpers
stylusTipOffset = [0 0 0];

% Per-specimen config (same as compute_contactArea_multiSpecimen.m)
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
        'minFrame',      250, ...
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
combinedRows = {};
allFlexions  = cell(numel(specimens),1);
allAI        = cell(numel(specimens),1);
allAmed      = cell(numel(specimens),1);
allAlat      = cell(numel(specimens),1);
allNames     = cell(numel(specimens),1);

for sIdx = 1:numel(specimens)
    s = specimens{sIdx};
    fprintf('\n========================================================\n');
    fprintf(' Specimen %d / %d: %s   tol=%.2f mm   frames=[%d, %d]   nSamples=%d\n', ...
        sIdx, numel(specimens), s.name, tol, s.minFrame, s.maxFrame, nSamples);
    fprintf('========================================================\n');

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
        warning('Could not locate kinematics dir for %s.', s.name); continue;
    end

    femurStl   = fullfile(modelDir, s.femurStl);
    patellaStl = fullfile(modelDir, s.patellaStl);
    if exist(femurStl,'file')~=2 || exist(patellaStl,'file')~=2
        warning('STLs missing for %s.', s.name); continue;
    end

    try
        out = processSpecimen(s, kinDir, femurStl, patellaStl, ...
                              tol, maxFlexionDeg, nSamples, ...
                              right_knee, isRightKnee, stylusTipOffset, ...
                              outDir, stamp);
        combinedRows = [combinedRows; out.rows]; %#ok<AGROW>
        allFlexions{sIdx} = out.flexionAngle;
        allAI{sIdx}       = out.AI;
        allAmed{sIdx}     = out.A_med;
        allAlat{sIdx}     = out.A_lat;
        allNames{sIdx}    = s.name;
    catch ME
        warning('Specimen %s failed: %s', s.name, ME.message);
        fprintf(2, '%s\n', getReport(ME, 'extended', 'hyperlinks','off'));
    end
end

%% ============================ MEAN ROWS =================================
validIdx = find(~cellfun(@isempty, allAI));
nValid   = numel(validIdx);

avgFlex = []; avgAI = []; avgAmed = []; avgAlat = [];
if nValid >= 1
    avgFlex = allFlexions{validIdx(1)};
    nPts = numel(avgFlex);
    AImat   = nan(nPts, nValid);
    Amedmat = nan(nPts, nValid);
    Alatmat = nan(nPts, nValid);
    for j = 1:nValid
        sIdx = validIdx(j);
        f = allFlexions{sIdx};
        if numel(f) == nPts && all(abs(f - avgFlex) < 1e-6)
            AImat(:, j)   = allAI{sIdx};
            Amedmat(:, j) = allAmed{sIdx};
            Alatmat(:, j) = allAlat{sIdx};
        else
            AImat(:, j)   = interp1(f, allAI{sIdx},   avgFlex, 'linear', NaN);
            Amedmat(:, j) = interp1(f, allAmed{sIdx}, avgFlex, 'linear', NaN);
            Alatmat(:, j) = interp1(f, allAlat{sIdx}, avgFlex, 'linear', NaN);
        end
    end
    avgAI   = mean(AImat,   2, 'omitnan');
    avgAmed = mean(Amedmat, 2, 'omitnan');
    avgAlat = mean(Alatmat, 2, 'omitnan');

    for k = 1:nPts
        combinedRows(end+1, :) = { ...
            'MEAN', NaN, avgFlex(k), avgAmed(k), avgAlat(k), ...
            avgAmed(k) + avgAlat(k), avgAI(k)}; %#ok<AGROW>
    end
end

%% ============================ COMBINED CSV ==============================
if isempty(combinedRows)
    error('No specimens produced any data. Nothing to write.');
end
T = cell2table(combinedRows, ...
    'VariableNames', {'specimen','frame','flexion_deg', ...
                      'A_med_mm2','A_lat_mm2','A_tot_mm2','AI'});
combinedCsv = fullfile(outDir, ...
    sprintf('PFasymmetry_combined_tol%.2fmm_%s.csv', tol, stamp));
writetable(T, combinedCsv);
fprintf('\nCombined CSV written: %s\n', combinedCsv);

%% ============================ OVERLAY PLOT ==============================
fig = figure('Color','w','Position',[100 100 1100 700]);
hold on; grid on; box on;
colors  = lines(numel(specimens));
markers = {'o','s','^'};

for sIdx = 1:numel(specimens)
    if isempty(allAI{sIdx}), continue; end
    plot(allFlexions{sIdx}, allAI{sIdx}, ...
        '-', 'Marker', markers{min(sIdx, numel(markers))}, ...
        'LineWidth', 1.6, 'MarkerSize', 6, ...
        'Color', colors(sIdx,:), 'MarkerFaceColor', colors(sIdx,:), ...
        'DisplayName', allNames{sIdx});
end

if ~isempty(avgAI)
    plot(avgFlex, avgAI, '--d', 'LineWidth', 3.0, 'MarkerSize', 9, ...
        'Color', [0 0 0], 'MarkerFaceColor', [0.3 0.3 0.3], ...
        'DisplayName', sprintf('MEAN of %d specimens', nValid));
end

yline(0,'k:','LineWidth',0.8,'HandleVisibility','off');
xlabel('Knee flexion (deg)');
ylabel('Asymmetry index AI    (+ medial,  - lateral)');
title(sprintf('PF medial-lateral asymmetry vs flexion   |   tol=%.2f mm   |   %d samples/specimen', ...
    tol, nSamples));
xlim([0 maxFlexionDeg]);
ylim([-1 1]);
legend('Location','best','Interpreter','none');

overlayPng = fullfile(outDir, sprintf('PFasymmetry_overlay_tol%.2fmm_%s.png', tol, stamp));
exportgraphics(fig, overlayPng, 'Resolution', 200);
fprintf('Overlay plot written: %s\n', overlayPng);

%% ============================ HEADLINE ==================================
fprintf('\n========================================================\n');
fprintf(' HEADLINE: medial-lateral asymmetry\n');
for sIdx = 1:numel(specimens)
    if isempty(allAI{sIdx}), continue; end
    fprintf('   %-8s: mean AI = %+.3f   median = %+.3f   std = %.3f\n', ...
        allNames{sIdx}, mean(allAI{sIdx},'omitnan'), ...
        median(allAI{sIdx},'omitnan'), std(allAI{sIdx},'omitnan'));
end
if ~isempty(avgAI)
    fprintf('   MEAN of %d: mean AI = %+.3f   median = %+.3f\n', ...
        nValid, mean(avgAI,'omitnan'), median(avgAI,'omitnan'));
end
fprintf('   (+ve = medial-biased, -ve = lateral-biased)\n');
fprintf('========================================================\n');


%% =========================================================================
%% Per-specimen worker
%% =========================================================================
function out = processSpecimen(s, kinDir, femurStl, patellaStl, ...
                               tol, maxFlexionDeg, nSamples, ...
                               right_knee, isRightKnee, stylusTipOffset, ...
                               outDir, stamp)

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
    assert(fEnd > fStart, '%s: maxFrame <= minFrame.', s.name);

    frameIdx = unique(round(linspace(fStart, fEnd, nSamples)));
    nA = numel(frameIdx);

    degPerFrame  = maxFlexionDeg / max(fEnd - fStart, 1);
    flexionAngle = (frameIdx(:) - fStart) * degPerFrame;
    fprintf('  sampling %d frames in [%d, %d]\n', nA, fStart, fEnd);

    AI    = nan(nA, 1);
    A_med = nan(nA, 1);
    A_lat = nan(nA, 1);
    A_tot = nan(nA, 1);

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

        % Transform meshes into world frame
        Vf_w = (wT_anatFem * [V_fem, ones(size(V_fem,1),1)].').'; Vf_w = Vf_w(:,1:3);
        Vp_w = (wT_anatPat * [V_pat, ones(size(V_pat,1),1)].').'; Vp_w = Vp_w(:,1:3);

        % Femur = master, patella = slave (PF analysis)
        femBody = buildBodyStruct(F_fem, Vf_w);
        patBody = buildBodyStruct(F_pat, Vp_w);

        try
            res = computeContactArea_STS_hybrid(femBody, patBody, tol);
        catch
            try
                res = computeContactArea_STS_hybrid(femBody, patBody, struct('tol', tol));
            catch ME
                warning('Contact calc failed at frame %d: %s', f, ME.message);
                continue;
            end
        end

        contactMask = res.contactMask;
        if isempty(contactMask) || numel(contactMask) ~= size(F_pat,1)
            continue;
        end
        contactMask = logical(contactMask(:));

        % Femur G-S frame in world coords
        femurFrame.origin = wT_anatFem(1:3, 4);
        femurFrame.i      = wT_anatFem(1:3, 1);
        femurFrame.j      = wT_anatFem(1:3, 2);
        femurFrame.k      = wT_anatFem(1:3, 3);   % medial-lateral

        % Compute asymmetry on patella triangles
        r = computeMedialLateralAsymmetryLocal(F_pat, Vp_w, contactMask, ...
                                               femurFrame, isRightKnee);
        AI(k)    = r.AI;
        A_med(k) = r.A_medial;
        A_lat(k) = r.A_lateral;
        A_tot(k) = r.A_total;

        fprintf('    sample %2d/%2d  frame %4d  flex=%6.2f deg  AI=%+.3f  A_med=%6.1f  A_lat=%6.1f  (%.1fs)\n', ...
            k, nA, f, flexionAngle(k), AI(k), A_med(k), A_lat(k), toc(tStart));
    end

    % Per-specimen CSV
    perSpecCsv = fullfile(outDir, ...
        sprintf('PFasymmetry_%s_tol%.2fmm_%s.csv', s.name, tol, stamp));
    writetable(table(frameIdx(:), flexionAngle, A_med, A_lat, A_tot, AI, ...
                     'VariableNames', {'frame','flexion_deg', ...
                     'A_med_mm2','A_lat_mm2','A_tot_mm2','AI'}), ...
               perSpecCsv);
    fprintf('  per-specimen CSV: %s\n', perSpecCsv);

    % Per-specimen plot
    fig = figure('Color','w','Position',[100 100 900 500], 'Visible','off');
    hold on; grid on; box on;
    plot(flexionAngle, AI, '-o', 'LineWidth', 1.8, 'MarkerSize', 6);
    yline(0, 'k:', 'LineWidth', 0.8);
    ylim([-1 1]); xlim([0 maxFlexionDeg]);
    xlabel('Knee flexion (deg)');
    ylabel('Asymmetry index AI    (+ medial,  - lateral)');
    title(sprintf('%s   |   PF asymmetry vs flexion   |   tol=%.2f mm', s.name, tol));
    perPng = fullfile(outDir, ...
        sprintf('PFasymmetry_%s_tol%.2fmm_%s.png', s.name, tol, stamp));
    exportgraphics(fig, perPng, 'Resolution', 200);
    close(fig);
    fprintf('  per-specimen plot: %s\n', perPng);

    rows = cell(nA, 7);
    for k = 1:nA
        rows{k,1} = s.name;
        rows{k,2} = frameIdx(k);
        rows{k,3} = flexionAngle(k);
        rows{k,4} = A_med(k);
        rows{k,5} = A_lat(k);
        rows{k,6} = A_tot(k);
        rows{k,7} = AI(k);
    end

    out.rows         = rows;
    out.flexionAngle = flexionAngle;
    out.AI           = AI;
    out.A_med        = A_med;
    out.A_lat        = A_lat;
end

%% =========================================================================
%% Local medial-lateral asymmetry (no external dependency)
%% =========================================================================
function out = computeMedialLateralAsymmetryLocal(F_slv, V_slv, contactMask, ...
                                                  femurFrame, isRightKnee)
% Self-contained version of computeMedialLateralAsymmetry that works
% directly from F, V (not from a buildBodyStruct struct) so it's robust
% to whatever field-name convention the body struct uses.

    if islogical(contactMask) == false
        contactMask = logical(contactMask);
    end
    contactMask = contactMask(:);

    if ~any(contactMask)
        out.A_total = 0; out.A_medial = 0; out.A_lateral = 0;
        out.medialFrac = NaN; out.AI = NaN; out.nContactTris = 0;
        return;
    end

    % Per-face area and centroid
    p1 = V_slv(F_slv(:,1), :);
    p2 = V_slv(F_slv(:,2), :);
    p3 = V_slv(F_slv(:,3), :);
    areas_all      = 0.5 * vecnorm(cross(p2 - p1, p3 - p1, 2), 2, 2);
    centroids_all  = (p1 + p2 + p3) / 3;

    centroids = centroids_all(contactMask, :);
    areas     = areas_all(contactMask);

    rel  = centroids - femurFrame.origin(:).';
    proj = rel * femurFrame.k(:);

    if isRightKnee
        isLateral = proj > 0;
    else
        isLateral = proj < 0;
    end
    isMedial = ~isLateral;

    A_lat = sum(areas(isLateral));
    A_med = sum(areas(isMedial));
    A_tot = A_lat + A_med;

    out.A_total      = A_tot;
    out.A_medial     = A_med;
    out.A_lateral    = A_lat;
    out.medialFrac   = A_med / A_tot;
    out.AI           = (A_med - A_lat) / A_tot;
    out.nContactTris = nnz(contactMask);
end

%% =========================================================================
%% Helpers (lifted from compute_contactArea_multiSpecimen.m)
%% =========================================================================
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
        'No stylus body found in %s. Bodies: %s', fname, strjoin(fns, ', '));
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