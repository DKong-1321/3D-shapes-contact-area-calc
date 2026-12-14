% PFcontact_averageAcrossSpecimens.m
% -------------------------------------------------------------------------
% Stage 2 of the cross-specimen heatmap pipeline.
%
% Reads the .mat file produced by PFcontact_perSpecimenAngleBins.m, aligns
% the three specimens' bones via their digitised anatomical frames (already
% baked into the body-frame meshes), optionally normalises bone size to
% MMO-09's bounding box, then maps MMO-10 and MMO-11 per-face contact
% percentages onto MMO-09's faces via nearest-centroid lookup. The three
% values per face are averaged to produce a single heatmap per angle.
%
% Output:
%   - 12 interactive heatmap figures (femur and patella, six angles)
%   - 2 combined 2x6 grid summary figures (one per bone)
%   - PNG snapshots of each figure at the default view (300 dpi)
%
% -------------------------------------------------------------------------

clear; clc; close all;

%% ============================ SETTINGS ==================================

projectRoot = project_root();
if isempty(projectRoot), projectRoot = pwd; end

dataDir = fullfile(projectRoot, 'out_PFcontact', 'crossSpecimen');
outDir  = fullfile(projectRoot, 'out_PFcontact', 'crossSpecimen', 'figures');
if ~exist(outDir,'dir'), mkdir(outDir); end

% --- input .mat: latest one in dataDir, or set explicitly ---
inputMat = '';
if isempty(inputMat)
    files = dir(fullfile(dataDir, 'contactBins_3specimens_*.mat'));
    assert(~isempty(files), 'No combined .mat found. Run Script A first.');
    [~, ix] = max([files.datenum]);
    inputMat = fullfile(files(ix).folder, files(ix).name);
end
fprintf('Loading: %s\n', inputMat);
S = load(inputMat);
spec             = S.spec;
targetAngles_deg = S.targetAngles_deg;
binHalfWidth_deg = S.binHalfWidth_deg;
tol              = S.tol;

% --- reference specimen (the bone everything else maps onto) ---
refSpecimenIdx = 1;   % 1 = MMO-09 (first in the spec list)
refStem = spec(refSpecimenIdx).stem;
fprintf('Reference specimen: %s\n', refStem);

% --- size normalisation? -------------------------------------------------
applySizeNormalisation = true;

% --- nearest-neighbour matching: maximum allowed distance (mm) in the
%     reference-frame coordinates. Faces with no neighbour closer than this
%     in another specimen get NaN for that specimen's contribution. ---
maxMatchDist_mm = 12;

% --- visual style --------------------------------------------------------
inactiveColor = [0.85 0.85 0.85];
cmapName      = 'hot';
cmapInvert    = true;
defaultView   = [35, 20];

%% ============================ ALIGN BONES ===============================
% Each specimen's mesh is already in its own anatomical frame (the meshes
% loaded by Script A are in body-frame, and the anatomical frame is the
% body frame after the digitised-landmark transform - the meshes were not
% transformed in Script A, but we will treat the centroids as already
% being in a consistent anatomical orientation because the body-fixed
% frames defined per specimen ARE the anatomical frames).
%
% So our "alignment" step is really just an optional rescaling.

nSpec   = numel(spec);
nBins   = numel(targetAngles_deg);
F_refFem = spec(refSpecimenIdx).F_fem;
V_refFem = spec(refSpecimenIdx).V_fem;
F_refPat = spec(refSpecimenIdx).F_pat;
V_refPat = spec(refSpecimenIdx).V_pat;
cRefFem  = spec(refSpecimenIdx).cFem_body;
cRefPat  = spec(refSpecimenIdx).cPat_body;

nF_refFem = size(F_refFem,1);
nF_refPat = size(F_refPat,1);

% Build per-specimen centroid arrays, optionally size-normalised to reference
cFem_aligned = cell(nSpec,1);
cPat_aligned = cell(nSpec,1);

bbFem_ref = max(V_refFem,[],1) - min(V_refFem,[],1);
bbPat_ref = max(V_refPat,[],1) - min(V_refPat,[],1);

for s = 1:nSpec
    cF = spec(s).cFem_body;
    cP = spec(s).cPat_body;
    if applySizeNormalisation && s ~= refSpecimenIdx
        % centre this specimen on its own centroid mean, scale to ref bbox,
        % then translate to the reference centroid mean.
        Vfem = spec(s).V_fem;
        Vpat = spec(s).V_pat;
        bbFem = max(Vfem,[],1) - min(Vfem,[],1);
        bbPat = max(Vpat,[],1) - min(Vpat,[],1);
        sFem = mean(bbFem_ref ./ max(bbFem, eps));
        sPat = mean(bbPat_ref ./ max(bbPat, eps));

        cF_centred = cF - mean(cF, 1);
        cP_centred = cP - mean(cP, 1);
        cF = cF_centred * sFem + mean(cRefFem, 1);
        cP = cP_centred * sPat + mean(cRefPat, 1);
        fprintf('  %s: size-norm scale (femur=%.3f, patella=%.3f)\n', ...
            spec(s).stem, sFem, sPat);
    end
    cFem_aligned{s} = cF;
    cPat_aligned{s} = cP;
end

%% ============================ NEAREST-FACE MAPPING ======================
% For each non-reference specimen, build a KD-tree on its (aligned)
% centroids and query nearest-neighbour for each reference face centroid.

mapFem = cell(nSpec,1);   % indices: face on specimen s nearest to each ref face
mapPat = cell(nSpec,1);
distFem = cell(nSpec,1);
distPat = cell(nSpec,1);

for s = 1:nSpec
    if s == refSpecimenIdx
        mapFem{s} = (1:nF_refFem)';
        mapPat{s} = (1:nF_refPat)';
        distFem{s} = zeros(nF_refFem,1);
        distPat{s} = zeros(nF_refPat,1);
        continue;
    end
    treeFem = KDTreeSearcher(cFem_aligned{s});
    treePat = KDTreeSearcher(cPat_aligned{s});
    [iF, dF] = knnsearch(treeFem, cRefFem, 'K', 1);
    [iP, dP] = knnsearch(treePat, cRefPat, 'K', 1);
    mapFem{s}  = iF;
    mapPat{s}  = iP;
    distFem{s} = dF;
    distPat{s} = dP;
    fprintf('  %s: femur match dist median=%.2f mm, p95=%.2f mm | patella median=%.2f mm, p95=%.2f mm\n', ...
        spec(s).stem, median(dF), prctile(dF,95), median(dP), prctile(dP,95));
end

%% ============================ AVERAGE ACROSS SPECIMENS ==================
% For each angle bin, build the averaged per-face contact-pct map on the
% reference bone. Faces whose match-distance exceeds maxMatchDist_mm for a
% particular specimen get that specimen excluded from the average.

avgFem = zeros(nF_refFem, nBins);
avgPat = zeros(nF_refPat, nBins);
nValidFem = zeros(nF_refFem, nBins);
nValidPat = zeros(nF_refPat, nBins);

for b = 1:nBins
    sumF = zeros(nF_refFem,1); cntF = zeros(nF_refFem,1);
    sumP = zeros(nF_refPat,1); cntP = zeros(nF_refPat,1);
    for s = 1:nSpec
        if isempty(spec(s).bins(b).pct_fem) || spec(s).bins(b).n_frames == 0
            continue;
        end
        pctF = spec(s).bins(b).pct_fem(:);
        pctP = spec(s).bins(b).pct_pat(:);

        % map onto reference faces
        mappedF = pctF(mapFem{s});
        mappedP = pctP(mapPat{s});

        % exclude faces beyond the max match distance
        okF = distFem{s} <= maxMatchDist_mm;
        okP = distPat{s} <= maxMatchDist_mm;

        sumF(okF) = sumF(okF) + mappedF(okF);
        cntF(okF) = cntF(okF) + 1;
        sumP(okP) = sumP(okP) + mappedP(okP);
        cntP(okP) = cntP(okP) + 1;
    end
    avgFem(:,b) = sumF ./ max(cntF, 1);
    avgFem(cntF == 0, b) = NaN;
    avgPat(:,b) = sumP ./ max(cntP, 1);
    avgPat(cntP == 0, b) = NaN;
    nValidFem(:,b) = cntF;
    nValidPat(:,b) = cntP;
    fprintf('  Bin %.0f deg: femur avg pct max=%.1f, patella avg pct max=%.1f\n', ...
        targetAngles_deg(b), max(avgFem(:,b),[],'omitnan'), max(avgPat(:,b),[],'omitnan'));
end

%% ============================ INDIVIDUAL FIGURES ========================
stamp = datestr(now,'yyyymmdd_HHMMSS');

for b = 1:nBins
    ang = targetAngles_deg(b);

    % --- femur ---
    figName = sprintf('AvgHeatmap_Femur_%03ddeg', ang);
    fig = buildInteractiveHeatmap(F_refFem, V_refFem, avgFem(:,b), ...
        sprintf('Femur  |  cross-specimen mean  |  flexion %d +/- %.1f deg  |  tol %.2f mm', ...
                ang, binHalfWidth_deg, tol), ...
        cmapName, cmapInvert, inactiveColor, defaultView, figName);
    outPng = fullfile(outDir, sprintf('%s_%s.png', figName, stamp));
    exportgraphics(fig, outPng, 'Resolution', 300, 'BackgroundColor','white');
    fprintf('Saved: %s\n', outPng);

    % --- patella ---
    figName = sprintf('AvgHeatmap_Patella_%03ddeg', ang);
    fig = buildInteractiveHeatmap(F_refPat, V_refPat, avgPat(:,b), ...
        sprintf('Patella  |  cross-specimen mean  |  flexion %d +/- %.1f deg  |  tol %.2f mm', ...
                ang, binHalfWidth_deg, tol), ...
        cmapName, cmapInvert, inactiveColor, defaultView, figName);
    outPng = fullfile(outDir, sprintf('%s_%s.png', figName, stamp));
    exportgraphics(fig, outPng, 'Resolution', 300, 'BackgroundColor','white');
    fprintf('Saved: %s\n', outPng);
end

%% ============================ GRID SUMMARY FIGURES ======================
% One 2x6 grid per bone, no buttons - just a static composite for the report.

% --- femur grid ---
figG = figure('Color','w','Position',[40 40 1900 700], ...
              'Name','AvgHeatmap_Femur_grid');
cmap = feval(cmapName, 256); if cmapInvert, cmap = flipud(cmap); end
globalMaxFem = max(avgFem(:), [], 'omitnan');
if isempty(globalMaxFem) || globalMaxFem <= 0, globalMaxFem = 1; end

for b = 1:nBins
    subplot(1, nBins, b);
    pct = avgFem(:,b);
    faceColors = scalarToFaceColors(pct, globalMaxFem, cmap, inactiveColor);
    patch('Faces',F_refFem, 'Vertices',V_refFem, ...
          'FaceVertexCData', faceColors, ...
          'FaceColor','flat', 'EdgeColor','none', ...
          'FaceLighting','gouraud', ...
          'AmbientStrength',0.5, 'DiffuseStrength',0.6, 'SpecularStrength',0.2);
    axis equal; axis off; view(defaultView); camlight headlight; lighting gouraud;
    title(sprintf('%d deg', targetAngles_deg(b)), 'FontSize', 11);
end
sgtitle(sprintf('Femur  |  cross-specimen mean contact frequency  |  tol %.2f mm', tol), 'FontSize', 13);
colormap(cmap); caxis([0 globalMaxFem]);
cb = colorbar('Position', [0.94 0.15 0.012 0.7]);
cb.Label.String = '% of frames in contact';
outPng = fullfile(outDir, sprintf('AvgHeatmap_Femur_grid_%s.png', stamp));
exportgraphics(figG, outPng, 'Resolution', 300, 'BackgroundColor','white');
fprintf('Saved grid: %s\n', outPng);

% --- patella grid ---
figG2 = figure('Color','w','Position',[40 40 1900 700], ...
               'Name','AvgHeatmap_Patella_grid');
globalMaxPat = max(avgPat(:), [], 'omitnan');
if isempty(globalMaxPat) || globalMaxPat <= 0, globalMaxPat = 1; end

for b = 1:nBins
    subplot(1, nBins, b);
    pct = avgPat(:,b);
    faceColors = scalarToFaceColors(pct, globalMaxPat, cmap, inactiveColor);
    patch('Faces',F_refPat, 'Vertices',V_refPat, ...
          'FaceVertexCData', faceColors, ...
          'FaceColor','flat', 'EdgeColor','none', ...
          'FaceLighting','gouraud', ...
          'AmbientStrength',0.5, 'DiffuseStrength',0.6, 'SpecularStrength',0.2);
    axis equal; axis off; view(defaultView); camlight headlight; lighting gouraud;
    title(sprintf('%d deg', targetAngles_deg(b)), 'FontSize', 11);
end
sgtitle(sprintf('Patella  |  cross-specimen mean contact frequency  |  tol %.2f mm', tol), 'FontSize', 13);
colormap(cmap); caxis([0 globalMaxPat]);
cb = colorbar('Position', [0.94 0.15 0.012 0.7]);
cb.Label.String = '% of frames in contact';
outPng = fullfile(outDir, sprintf('AvgHeatmap_Patella_grid_%s.png', stamp));
exportgraphics(figG2, outPng, 'Resolution', 300, 'BackgroundColor','white');
fprintf('Saved grid: %s\n', outPng);

%% ============================ SAVE AVERAGED DATA ========================
avgMat = fullfile(dataDir, sprintf('contactBins_avg_%s.mat', stamp));
save(avgMat, 'avgFem', 'avgPat', 'nValidFem', 'nValidPat', ...
             'F_refFem', 'V_refFem', 'F_refPat', 'V_refPat', ...
             'targetAngles_deg', 'binHalfWidth_deg', 'refStem', '-v7.3');
fprintf('Saved averaged data: %s\n', avgMat);

fprintf('\nAll done.\n');


%% =========================================================================
%% LOCAL FUNCTIONS
%% =========================================================================

function fig = buildInteractiveHeatmap(F, V, pct, titleStr, cmapName, cmapInvert, ...
                                       inactiveColor, defaultView, figName)
    fig = figure('Color','w','Position',[80 60 1100 850], ...
                 'Renderer','opengl', 'Name', figName, 'NumberTitle','off');
    ax = axes('Parent', fig, 'Position', [0.06 0.10 0.78 0.84]);
    hold(ax,'on'); axis(ax,'equal'); grid(ax,'on'); box(ax,'on');
    xlabel(ax,'X (mm)'); ylabel(ax,'Y (mm)'); zlabel(ax,'Z (mm)');

    cmap = feval(cmapName, 256); if cmapInvert, cmap = flipud(cmap); end
    pctMax = max(pct, [], 'omitnan');
    if isempty(pctMax) || pctMax <= 0, pctMax = 1; end

    faceColors = scalarToFaceColors(pct, pctMax, cmap, inactiveColor);

    patch(ax, 'Faces',F, 'Vertices',V, ...
          'FaceVertexCData', faceColors, ...
          'FaceColor','flat', 'EdgeColor','none', ...
          'FaceLighting','gouraud', ...
          'AmbientStrength',0.5, 'DiffuseStrength',0.6, 'SpecularStrength',0.2);

    camlight(ax,'headlight'); lighting(ax,'gouraud'); material(ax,'dull');

    colormap(ax, cmap); caxis(ax, [0 pctMax]);
    cb = colorbar(ax, 'eastoutside');
    cb.Label.String = '% of frames in contact';

    title(ax, titleStr, 'FontSize', 11);
    rotate3d(ax, 'on');
    view(ax, defaultView(1), defaultView(2));

    % --- view-preset buttons ---
    btnW = 110; btnH = 30; btnX = 970; btnYstart = 780; btnSpacing = 38;
    views = { ...
        'Anterior',     [  0,  0]; ...
        'Posterior',    [180,  0]; ...
        'Lateral',      [ 90,  0]; ...
        'Medial',       [-90,  0]; ...
        'Distal/Axial', [  0,-90]; ...
        'Proximal',     [  0, 90]; ...
        'Default 3D',   defaultView };
    for i = 1:size(views,1)
        uicontrol(fig, 'Style','pushbutton', 'String', views{i,1}, ...
            'Position', [btnX, btnYstart - (i-1)*btnSpacing, btnW, btnH], ...
            'Callback', @(src,evt) view(ax, views{i,2}(1), views{i,2}(2)));
    end
    uicontrol(fig, 'Style','pushbutton', ...
        'String','Save view (300 dpi)', ...
        'BackgroundColor', [0.85 1.0 0.85], 'FontWeight','bold', ...
        'Position', [btnX, btnYstart - size(views,1)*btnSpacing - 10, btnW, btnH], ...
        'Callback', @(src,evt) saveCurrentView(fig, ax, figName));
end

function saveCurrentView(fig, ax, figName)
    [az, el] = view(ax);
    stamp = datestr(now,'yyyymmdd_HHMMSS');
    outDir = fullfile(pwd, 'out_PFcontact', 'crossSpecimen', 'figures');
    if ~exist(outDir,'dir'), mkdir(outDir); end
    fname = sprintf('%s_az%+04d_el%+04d_%s.png', figName, round(az), round(el), stamp);
    outPath = fullfile(outDir, fname);
    exportgraphics(fig, outPath, 'Resolution', 300, 'BackgroundColor','white');
    fprintf('Saved: %s\n', outPath);
end

function faceColors = scalarToFaceColors(pct, pctMax, cmap, inactiveColor)
    nF = numel(pct);
    faceColors = repmat(inactiveColor, nF, 1);
    if pctMax <= 0, return; end
    active = ~isnan(pct) & pct > 0;
    if ~any(active), return; end
    normPct = pct(active) / pctMax;
    idx = max(1, min(256, ceil(normPct * 256)));
    faceColors(active, :) = cmap(idx, :);
end