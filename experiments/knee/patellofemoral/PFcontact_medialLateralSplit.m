% PFcontact_medialLateralSplit.m
% -------------------------------------------------------------------------
% Stage 3 of the cross-specimen heatmap pipeline.
%
% This revision targets the two report figures (Fig 3 and Fig 8):
%   * captions/titles enlarged to font 24+
%   * medial/lateral split made clear: the dividing plane is more visible
%     (higher alpha, darker edge, bolder boundary line), and Fig 3 now draws
%     the boundary too (previously it had none).
% Femur-size fix retained: panels set limits from the MESH only
% (axis tight -> camzoom -> axis manual), then draw the plane.
% -------------------------------------------------------------------------

clear; clc; close all;

%% ============================ SETTINGS ==================================

projectRoot = project_root();
if isempty(projectRoot), projectRoot = pwd; end

dataDir = fullfile(projectRoot, 'out_PFcontact', 'crossSpecimen');
outDir  = fullfile(projectRoot, 'out_PFcontact', 'crossSpecimen', 'figures_medialLateral');
if ~exist(outDir,'dir'), mkdir(outDir); end

inputMat = '';
if isempty(inputMat)
    files = dir(fullfile(dataDir, 'contactBins_3specimens_*.mat'));
    assert(~isempty(files), 'No combined .mat found. Run Stage 1 first.');
    [~, ix] = max([files.datenum]);
    inputMat = fullfile(files(ix).folder, files(ix).name);
end
fprintf('Loading: %s\n', inputMat);
S = load(inputMat);
spec             = S.spec;
targetAngles_deg = S.targetAngles_deg;
binHalfWidth_deg = S.binHalfWidth_deg;
tol              = S.tol;

refSpecimenIdx = 1;                 % 1 = MMO-09
refStem = spec(refSpecimenIdx).stem;
fprintf('Reference specimen: %s\n', refStem);

right_knee = false;

applySizeNormalisation = true;
maxMatchDist_mm        = 12;

keyAngles_deg = [0, 10, 20, 30, 40];

patellaView = [  0,  0];
femurView   = [180,  0];
diagramView = [ 35, 20];

femurKeepFraction = 0.30;
femurCropAxis     = 3;

patellaZoom = 1.10;
femurZoom   = 1.1;

meanScaleMax = 60;

flipSides = false;

% --- caption font for the report figures (Fig 3 & Fig 8) -----------------
capFont = 24;

inactiveColor = [0.85 0.85 0.85];
cmapName      = 'hot';
cmapInvert    = true;
medialColor   = [0.27 0.47 0.80];
lateralColor  = [0.88 0.43 0.20];
planeColor    = [0.40 0.40 0.45];
planeAlpha    = 0.30;            % was 0.16 -- plane now clearly visible

stamp = datestr(now,'yyyymmdd_HHMMSS');
cmap  = feval(cmapName, 256); if cmapInvert, cmap = flipud(cmap); end

%% ====================== CROSS-SPECIMEN AVERAGE ==========================
nSpec   = numel(spec);
nBins   = numel(targetAngles_deg);

F_refFem = spec(refSpecimenIdx).F_fem;  V_refFem = spec(refSpecimenIdx).V_fem;
F_refPat = spec(refSpecimenIdx).F_pat;  V_refPat = spec(refSpecimenIdx).V_pat;
cRefFem  = spec(refSpecimenIdx).cFem_body;
cRefPat  = spec(refSpecimenIdx).cPat_body;

nF_refFem = size(F_refFem,1);
nF_refPat = size(F_refPat,1);

bbFem_ref = max(V_refFem,[],1) - min(V_refFem,[],1);
bbPat_ref = max(V_refPat,[],1) - min(V_refPat,[],1);

cFem_aligned = cell(nSpec,1);  cPat_aligned = cell(nSpec,1);
for s = 1:nSpec
    cF = spec(s).cFem_body;  cP = spec(s).cPat_body;
    if applySizeNormalisation && s ~= refSpecimenIdx
        bbFem = max(spec(s).V_fem,[],1) - min(spec(s).V_fem,[],1);
        bbPat = max(spec(s).V_pat,[],1) - min(spec(s).V_pat,[],1);
        sFem  = mean(bbFem_ref ./ max(bbFem, eps));
        sPat  = mean(bbPat_ref ./ max(bbPat, eps));
        cF = (cF - mean(cF,1)) * sFem + mean(cRefFem,1);
        cP = (cP - mean(cP,1)) * sPat + mean(cRefPat,1);
        fprintf('  %s: size-norm (femur=%.3f, patella=%.3f)\n', spec(s).stem, sFem, sPat);
    end
    cFem_aligned{s} = cF;  cPat_aligned{s} = cP;
end

mapFem=cell(nSpec,1); mapPat=cell(nSpec,1); distFem=cell(nSpec,1); distPat=cell(nSpec,1);
for s = 1:nSpec
    if s == refSpecimenIdx
        mapFem{s}=(1:nF_refFem)'; mapPat{s}=(1:nF_refPat)';
        distFem{s}=zeros(nF_refFem,1); distPat{s}=zeros(nF_refPat,1); continue;
    end
    [iF,dF] = knnsearch(KDTreeSearcher(cFem_aligned{s}), cRefFem, 'K', 1);
    [iP,dP] = knnsearch(KDTreeSearcher(cPat_aligned{s}), cRefPat, 'K', 1);
    mapFem{s}=iF; mapPat{s}=iP; distFem{s}=dF; distPat{s}=dP;
    fprintf('  %s: fem med=%.2f/p95=%.2f mm | pat med=%.2f/p95=%.2f mm\n', ...
        spec(s).stem, median(dF), prctile(dF,95), median(dP), prctile(dP,95));
end

avgFem = nan(nF_refFem, nBins);  avgPat = nan(nF_refPat, nBins);
for b = 1:nBins
    sumF=zeros(nF_refFem,1); cntF=zeros(nF_refFem,1);
    sumP=zeros(nF_refPat,1); cntP=zeros(nF_refPat,1);
    for s = 1:nSpec
        if isempty(spec(s).bins(b).pct_pat) || spec(s).bins(b).n_frames == 0, continue; end
        mappedF = spec(s).bins(b).pct_fem(mapFem{s});
        mappedP = spec(s).bins(b).pct_pat(mapPat{s});
        okF = distFem{s} <= maxMatchDist_mm;  okP = distPat{s} <= maxMatchDist_mm;
        sumF(okF)=sumF(okF)+mappedF(okF); cntF(okF)=cntF(okF)+1;
        sumP(okP)=sumP(okP)+mappedP(okP); cntP(okP)=cntP(okP)+1;
    end
    avgFem(cntF>0,b) = sumF(cntF>0)./cntF(cntF>0);
    avgPat(cntP>0,b) = sumP(cntP>0)./cntP(cntP>0);
end

areaPat_ref = triAreas(F_refPat, V_refPat);

[tf, keyIdx] = ismember(keyAngles_deg, targetAngles_deg);
if ~all(tf)
    fprintf('Note: dropping key angles not in the loaded bins: %s\n', mat2str(keyAngles_deg(~tf)));
end
keyAngles_deg = keyAngles_deg(tf);
keyIdx        = keyIdx(tf);
assert(~isempty(keyIdx), 'None of keyAngles_deg are present in the loaded bins.');
allIdx = 1:nBins;

%% ====================== FEMUR DISTAL CROP ===============================
coord = cRefFem(:, femurCropAxis);
hasC  = any(avgFem > 0, 2);
if any(hasC), distalLow = mean(coord(hasC)) < mean(coord);
else,         distalLow = true; end
lo = min(coord); hi = max(coord); rng = max(hi - lo, eps);
if distalLow
    keepFem = coord <= lo + femurKeepFraction*rng;   endLabel = 'low';
else
    keepFem = coord >= hi - femurKeepFraction*rng;    endLabel = 'high';
end
[Ffem_c, Vfem_c] = subsetMesh(F_refFem, V_refFem, keepFem);
avgFem_c = avgFem(keepFem, :);
fprintf('Femur crop: keeping %d / %d faces (distal %.0f%% along axis %d, %s end).\n', ...
        nnz(keepFem), nF_refFem, 100*femurKeepFraction, femurCropAxis, endLabel);

%% ====================== MEDIAL/LATERAL GEOMETRY =========================
lm = spec(refSpecimenIdx).landmarks;

assert(exist('defineBodyFixedFramePatella_4points','file')==2, ...
    'defineBodyFixedFramePatella_4points.m must be on the path (run from project root).');
pMed_tr=lm.pL_med(:)'; pLat_tr=lm.pL_lat(:)'; pProx_tr=lm.pL_prox(:)'; pDist_tr=lm.pL_dist(:)';
[trkT_anat_pat,~] = defineBodyFixedFramePatella_4points(pMed_tr,pLat_tr,pDist_tr,pProx_tr,right_knee);
pMed=toAnat(pMed_tr,trkT_anat_pat); pLat=toAnat(pLat_tr,trkT_anat_pat);
pProx=toAnat(pProx_tr,trkT_anat_pat); pDist=toAnat(pDist_tr,trkT_anat_pat);

originPat = 0.5*(pMed + pLat);
mlAxisPat = unitVec(pLat - pMed);
supRawPat = unitVec(pProx - pDist);
if flipSides, mlAxisPat = -mlAxisPat; end
supInPlanePat = unitVec(supRawPat - dot(supRawPat,mlAxisPat)*mlAxisPat);
paInPlanePat  = unitVec(cross(mlAxisPat, supInPlanePat));
bndPat = struct('origin',originPat,'sup',supInPlanePat,'pa',paInPlanePat);

sideProj = (cRefPat - originPat) * mlAxisPat(:);
isLat = sideProj >  0;  isMed = sideProj <= 0;
fprintf('\nPatella split diagnostic:\n');
fprintf('  projection range %.1f .. %.1f mm | %d lateral, %d medial faces\n', ...
        min(sideProj), max(sideProj), nnz(isLat), nnz(isMed));
fprintf('  origin-to-mesh-centroid %.1f mm (small => landmark frame OK)\n', ...
        norm(originPat - mean(V_refPat,1)));
fprintf('  set flipSides=true if the two sides look swapped.\n');

bndFem = [];
if exist('defineBodyFixedFrameFemur_v2','file')==2
    fMed_tr=lm.fL_med(:)'; fLat_tr=lm.fL_lat(:)'; fProx_tr=lm.fL_prox(:)';
    [trkT_anat_fem,~] = defineBodyFixedFrameFemur_v2(fMed_tr,fLat_tr,fProx_tr,right_knee);
    fMed=toAnat(fMed_tr,trkT_anat_fem); fLat=toAnat(fLat_tr,trkT_anat_fem);
    fProx=toAnat(fProx_tr,trkT_anat_fem);
    originFem = 0.5*(fMed + fLat);
    mlAxisFem = unitVec(fLat - fMed);
    if flipSides, mlAxisFem = -mlAxisFem; end
    supRawFem = unitVec(fProx - originFem);
    supInPlaneFem = unitVec(supRawFem - dot(supRawFem,mlAxisFem)*mlAxisFem);
    paInPlaneFem  = unitVec(cross(mlAxisFem, supInPlaneFem));
    bndFem = struct('origin',originFem,'sup',supInPlaneFem,'pa',paInPlaneFem);
else
    warning('defineBodyFixedFrameFemur_v2 not found; femur boundary omitted.');
end

gMaxPat = nanmaxpos(avgPat(:));
gMaxFem = nanmaxpos(avgFem_c(:));

%% ====================== METHODS DIAGRAM (patella) =======================
sideColors = repmat(medialColor, nF_refPat, 1);
sideColors(isLat,:) = repmat(lateralColor, nnz(isLat), 1);

figD = figure('Color','w','Position',[80 60 1100 850],'Renderer','opengl', ...
              'Name','MedialLateralSplit_diagram','NumberTitle','off');
axD = axes('Parent',figD,'Position',[0.06 0.10 0.78 0.84]);
hold(axD,'on'); axis(axD,'equal'); axis(axD,'vis3d'); grid(axD,'on'); box(axD,'on');
xlabel(axD,'X (mm)'); ylabel(axD,'Y (mm)'); zlabel(axD,'Z (mm)');
patch(axD,'Faces',F_refPat,'Vertices',V_refPat,'FaceVertexCData',sideColors, ...
      'FaceColor','flat','EdgeColor','none','FaceLighting','gouraud', ...
      'AmbientStrength',0.55,'DiffuseStrength',0.6,'SpecularStrength',0.15);
drawDividingPlane(axD, bndPat.origin, bndPat.sup, bndPat.pa, V_refPat, planeColor, planeAlpha, 1.0);
drawAxesAndLandmarks(axD, originPat, mlAxisPat, supInPlanePat, paInPlanePat, ...
                     pMed, pLat, pProx, pDist, V_refPat);
camlight(axD,'headlight'); lighting(axD,'gouraud'); material(axD,'dull');
legend(axD, {'Medial facet','Lateral facet','Dividing plane'}, ...
       'Location','southoutside','Orientation','horizontal');
rotate3d(axD,'on'); view(axD, diagramView(1), diagramView(2));
addViewButtons(figD, axD, diagramView);
savePng(figD, fullfile(outDir, sprintf('MedialLateralSplit_diagram_%s.png', stamp)));

%% ====================== FIG 1: PATELLA KEY FLEXIONS =====================
buildBoneStrip('Patella', F_refPat, V_refPat, avgPat, targetAngles_deg, keyIdx, ...
    gMaxPat, patellaView, patellaZoom, cmap, inactiveColor, [], planeColor, planeAlpha, tol, ...
    'Fig1_Patella_keyFlexions', outDir, stamp);

%% ====================== FIG 2: FEMUR KEY FLEXIONS =======================
buildBoneStrip('Femur (distal 30%)', Ffem_c, Vfem_c, avgFem_c, targetAngles_deg, keyIdx, ...
    gMaxFem, femurView, femurZoom, cmap, inactiveColor, [], planeColor, planeAlpha, tol, ...
    'Fig2_Femur_keyFlexions', outDir, stamp);

%% ====================== FIG 3: PATELLA + FEMUR COMBINED =================
% now draws the medial/lateral boundary (bndPat, bndFem) and uses big captions
buildCombined(targetAngles_deg, keyIdx, ...
    F_refPat, V_refPat, avgPat, patellaView, patellaZoom, bndPat, ...
    Ffem_c, Vfem_c, avgFem_c, femurView, femurZoom, bndFem, ...
    max(gMaxPat,gMaxFem), cmap, inactiveColor, planeColor, planeAlpha, tol, capFont, ...
    'Fig3_PatellaFemur_keyFlexions', outDir, stamp);

%% ====================== FIG 4: PATELLA ALL BINS + BOUNDARY ==============
buildBoneStrip('Patella', F_refPat, V_refPat, avgPat, targetAngles_deg, allIdx, ...
    gMaxPat, patellaView, patellaZoom, cmap, inactiveColor, bndPat, planeColor, planeAlpha, tol, ...
    'Fig4_Patella_allBins_boundary', outDir, stamp);

%% ====================== FIG 5: FEMUR ALL BINS + BOUNDARY ================
buildBoneStrip('Femur (distal 30%)', Ffem_c, Vfem_c, avgFem_c, targetAngles_deg, allIdx, ...
    gMaxFem, femurView, femurZoom, cmap, inactiveColor, bndFem, planeColor, planeAlpha, tol, ...
    'Fig5_Femur_allBins_boundary', outDir, stamp);

%% ====================== FACET CONTACT-AREA (patella) ====================
latArea = zeros(nBins,1); medArea = zeros(nBins,1);
for b = 1:nBins
    frac = avgPat(:,b)/100; frac(isnan(frac)) = 0;
    contrib = areaPat_ref .* frac;
    latArea(b) = sum(contrib(isLat));
    medArea(b) = sum(contrib(isMed));
end
ratioLM = latArea ./ max(medArea, eps);

fracAll = mean(avgPat,2,'omitnan')/100; fracAll(isnan(fracAll)) = 0;
contribAll = areaPat_ref .* fracAll;
latAreaAll = sum(contribAll(isLat)); medAreaAll = sum(contribAll(isMed));
ratioAll   = latAreaAll / max(medAreaAll, eps);

fprintf('\n%-10s %14s %14s %12s\n','Flexion','LateralArea','MedialArea','Lat:Med');
for b = 1:nBins
    fprintf('%6d deg %12.2f %14.2f %12.2f\n', targetAngles_deg(b), latArea(b), medArea(b), ratioLM(b));
end
fprintf('%-10s %12.2f %14.2f %12.2f\n','Overall', latAreaAll, medAreaAll, ratioAll);

T = table(targetAngles_deg(:), latArea, medArea, ratioLM, ...
    'VariableNames', {'flexion_deg','lateral_area_mm2','medial_area_mm2','lat_med_ratio'});
csvPath = fullfile(outDir, sprintf('medialLateral_contactArea_%s.csv', stamp));
writetable(T, csvPath);
fprintf('Saved table: %s\n', csvPath);

figB = figure('Color','w','Position',[80 80 1000 760],'Name','MedialLateral_contactArea','NumberTitle','off');
subplot(2,1,1);
hb = bar(targetAngles_deg, [latArea medArea], 'grouped');
hb(1).FaceColor = lateralColor; hb(2).FaceColor = medialColor;
xlabel('Flexion angle (deg)'); ylabel('Contact area (mm^2)');
legend({'Lateral facet','Medial facet'}, 'Location','northeast');
grid on;
subplot(2,1,2);
plot(targetAngles_deg, ratioLM, '-o', 'LineWidth', 1.6, ...
     'MarkerFaceColor', lateralColor, 'Color', lateralColor);
yline(1, '--k', 'equal');
xlabel('Flexion angle (deg)'); ylabel('Lateral : Medial ratio');
grid on;
savePng(figB, fullfile(outDir, sprintf('MedialLateral_contactArea_%s.png', stamp)));

%% ====================== MEAN-ACROSS-BINS FIGURES =======================
meanPat   = mean(avgPat,   2, 'omitnan');
meanFem_c = mean(avgFem_c, 2, 'omitnan');

buildMeanOverlay('Patella', F_refPat, V_refPat, meanPat, meanScaleMax, patellaView, patellaZoom, ...
    cmap, inactiveColor, bndPat, planeColor, planeAlpha, tol, ...
    'Fig6_Patella_meanAllBins_boundary', outDir, stamp);

buildMeanOverlay('Femur (distal 30%)', Ffem_c, Vfem_c, meanFem_c, meanScaleMax, femurView, femurZoom, ...
    cmap, inactiveColor, bndFem, planeColor, planeAlpha, tol, ...
    'Fig7_Femur_meanAllBins_boundary', outDir, stamp);

% FIG 8: big captions + visible split
buildCombinedMean(meanPat, F_refPat, V_refPat, patellaView, patellaZoom, bndPat, ...
    meanFem_c, Ffem_c, Vfem_c, femurView, femurZoom, bndFem, ...
    meanScaleMax, cmap, inactiveColor, planeColor, planeAlpha, tol, capFont, ...
    'Fig8_PatellaFemur_meanAllBins', outDir, stamp);

%% ====================== FEMUR FACET DIAGNOSTICS =========================
if ~isempty(bndFem)
    areaFem_ref = triAreas(F_refFem, V_refFem);
    sideProjFem = (cRefFem - bndFem.origin) * mlAxisFem(:);
    isLatFem = sideProjFem > 0;  isMedFem = sideProjFem <= 0;

    isLatFem_c = isLatFem(keepFem);
    sideColF = repmat(medialColor, size(Ffem_c,1), 1);
    sideColF(isLatFem_c,:) = repmat(lateralColor, nnz(isLatFem_c), 1);
    figFD = figure('Color','w','Position',[80 60 1100 850],'Renderer','opengl', ...
                   'Name','Fig9_Femur_split_diagram','NumberTitle','off');
    axFD = axes('Parent',figFD,'Position',[0.06 0.10 0.78 0.84]);
    hold(axFD,'on'); axis(axFD,'equal'); axis(axFD,'vis3d'); grid(axFD,'on'); box(axFD,'on');
    xlabel(axFD,'X (mm)'); ylabel(axFD,'Y (mm)'); zlabel(axFD,'Z (mm)');
    patch(axFD,'Faces',Ffem_c,'Vertices',Vfem_c,'FaceVertexCData',sideColF, ...
          'FaceColor','flat','EdgeColor','none','FaceLighting','gouraud', ...
          'AmbientStrength',0.55,'DiffuseStrength',0.6,'SpecularStrength',0.15);
    drawDividingPlane(axFD, bndFem.origin, bndFem.sup, bndFem.pa, Vfem_c, planeColor, planeAlpha, 1.0);
    drawBoundaryLine(axFD, bndFem.origin, bndFem.sup, Vfem_c);
    drawAxes(axFD, bndFem.origin, mlAxisFem, bndFem.sup, bndFem.pa, Vfem_c);
    drawLandmarks(axFD, [fMed; fLat; fProx], bndFem.origin);
    camlight(axFD,'headlight'); lighting(axFD,'gouraud'); material(axFD,'dull');
    legend(axFD, {'Medial','Lateral','Plane'}, 'Location','southoutside','Orientation','horizontal');
    rotate3d(axFD,'on'); view(axFD, diagramView(1), diagramView(2));
    axis(axFD,'tight'); camzoom(axFD, 1.3);
    addViewButtons(figFD, axFD, diagramView);
    savePng(figFD, fullfile(outDir, sprintf('Fig9_Femur_split_diagram_%s.png', stamp)));

    latAreaF = zeros(nBins,1); medAreaF = zeros(nBins,1);
    for b = 1:nBins
        frac = avgFem(:,b)/100; frac(isnan(frac)) = 0;
        contrib = areaFem_ref .* frac;
        latAreaF(b) = sum(contrib(isLatFem));
        medAreaF(b) = sum(contrib(isMedFem));
    end
    ratioF = latAreaF ./ max(medAreaF, eps);
    figFB = figure('Color','w','Position',[80 80 1000 760], ...
                   'Name','Fig10_Femur_facetArea','NumberTitle','off');
    subplot(2,1,1);
    hbF = bar(targetAngles_deg, [latAreaF medAreaF], 'grouped');
    hbF(1).FaceColor = lateralColor; hbF(2).FaceColor = medialColor;
    xlabel('Flexion angle (deg)'); ylabel('Contact area (mm^2)');
    legend({'Lateral','Medial'}, 'Location','northeast');
    grid on;
    subplot(2,1,2);
    plot(targetAngles_deg, ratioF, '-o','LineWidth',1.6, ...
         'MarkerFaceColor',lateralColor,'Color',lateralColor);
    yline(1,'--k','equal'); xlabel('Flexion angle (deg)'); ylabel('Lateral : Medial');
    grid on;
    savePng(figFB, fullfile(outDir, sprintf('Fig10_Femur_facetArea_%s.png', stamp)));
end

fprintf('\nAll done.\n');


%% =========================================================================
%% LOCAL FUNCTIONS
%% =========================================================================

function buildBoneStrip(boneLabel, F, V, avgPct, angles, idxSel, gMax, ...
        viewAngle, zoomFactor, cmap, inactiveColor, bnd, planeColor, planeAlpha, tol, figTag, outDir, stamp)
    n = numel(idxSel);
    fig = figure('Color','w','Position',[20 60 360*n+220 560], ...
                 'Name', figTag, 'NumberTitle','off','Renderer','opengl');
    for j = 1:n
        b = idxSel(j);
        ax = subplot(1, n, j);
        colors = scalarToFaceColors(avgPct(:,b), gMax, cmap, inactiveColor);
        patch(ax,'Faces',F,'Vertices',V,'FaceVertexCData',colors, ...
              'FaceColor','flat','EdgeColor','none','FaceLighting','gouraud', ...
              'AmbientStrength',0.5,'DiffuseStrength',0.6,'SpecularStrength',0.2);
        hold(ax,'on'); axis(ax,'equal'); axis(ax,'off');
        view(ax, viewAngle(1), viewAngle(2)); camlight(ax,'headlight'); lighting(ax,'gouraud');
        axis(ax,'tight');
        if zoomFactor ~= 1, camzoom(ax, zoomFactor); end
        axis(ax,'manual');
        if ~isempty(bnd)
            drawDividingPlane(ax, bnd.origin, bnd.sup, bnd.pa, V, planeColor, planeAlpha, 1.4);
            drawBoundaryLine(ax, bnd.origin, bnd.sup, V);
        end
        title(ax, sprintf('%d deg', angles(b)), 'FontSize', 12);
    end
    axCb = axes('Parent',fig,'Position',[0.925 0.12 0.02 0.76],'Visible','off');
    colormap(axCb, cmap); caxis(axCb,[0 gMax]);
    cb = colorbar(axCb,'eastoutside');
    cb.Position = [0.925 0.12 0.022 0.76];
    cb.FontSize = 14;
    cb.Label.String = '% of frames in contact';
    cb.Label.FontSize = 15;
    savePng(fig, fullfile(outDir, sprintf('%s_%s.png', figTag, stamp)));
end

function buildCombined(angles, idxSel, Fp, Vp, avgP, viewP, zoomP, bndP, Ff, Vf, avgF, viewF, zoomF, bndF, ...
                       gMax, cmap, inactiveColor, planeColor, planeAlpha, tol, capFont, figTag, outDir, stamp)
    n = numel(idxSel);
    fig = figure('Color','w','Position',[20 40 360*n+240 820], ...
                 'Name', figTag, 'NumberTitle','off','Renderer','opengl');
    for j = 1:n
        b = idxSel(j);
        % patella (top row)
        ax1 = subplot(2, n, j);
        c1 = scalarToFaceColors(avgP(:,b), gMax, cmap, inactiveColor);
        patch(ax1,'Faces',Fp,'Vertices',Vp,'FaceVertexCData',c1, ...
              'FaceColor','flat','EdgeColor','none','FaceLighting','gouraud', ...
              'AmbientStrength',0.5,'DiffuseStrength',0.6,'SpecularStrength',0.2);
        hold(ax1,'on'); axis(ax1,'equal'); axis(ax1,'off'); view(ax1, viewP(1), viewP(2));
        camlight(ax1,'headlight'); lighting(ax1,'gouraud');
        axis(ax1,'tight'); if zoomP ~= 1, camzoom(ax1, zoomP); end
        axis(ax1,'manual');
        if ~isempty(bndP)
            drawDividingPlane(ax1, bndP.origin, bndP.sup, bndP.pa, Vp, planeColor, planeAlpha, 1.6);
            drawBoundaryLine(ax1, bndP.origin, bndP.sup, Vp);
        end
        title(ax1, sprintf('%d deg', angles(b)), 'FontSize', capFont, 'FontWeight','bold');
        % femur (bottom row)
        ax2 = subplot(2, n, n+j);
        c2 = scalarToFaceColors(avgF(:,b), gMax, cmap, inactiveColor);
        patch(ax2,'Faces',Ff,'Vertices',Vf,'FaceVertexCData',c2, ...
              'FaceColor','flat','EdgeColor','none','FaceLighting','gouraud', ...
              'AmbientStrength',0.5,'DiffuseStrength',0.6,'SpecularStrength',0.2);
        hold(ax2,'on'); axis(ax2,'equal'); axis(ax2,'off'); view(ax2, viewF(1), viewF(2));
        camlight(ax2,'headlight'); lighting(ax2,'gouraud');
        axis(ax2,'tight'); if zoomF ~= 1, camzoom(ax2, zoomF); end
        axis(ax2,'manual');
        if ~isempty(bndF)
            drawDividingPlane(ax2, bndF.origin, bndF.sup, bndF.pa, Vf, planeColor, planeAlpha, 1.6);
            drawBoundaryLine(ax2, bndF.origin, bndF.sup, Vf);
        end
    end
    annotation(fig,'textbox',[0.0 0.66 0.10 0.10],'String','Patella', ...
        'EdgeColor','none','FontWeight','bold','FontSize',capFont,'HorizontalAlignment','center');
    annotation(fig,'textbox',[0.0 0.22 0.10 0.10],'String','Femur', ...
        'EdgeColor','none','FontWeight','bold','FontSize',capFont,'HorizontalAlignment','center');
    axCb = axes('Parent',fig,'Position',[0.925 0.12 0.02 0.76],'Visible','off');
    colormap(axCb, cmap); caxis(axCb,[0 gMax]);
    cb = colorbar(axCb,'eastoutside');
    cb.Position = [0.925 0.12 0.022 0.76];
    cb.FontSize = 16;
    cb.Label.String = '% of frames in contact';
    cb.Label.FontSize = 18;
    sgtitle('');
    savePng(fig, fullfile(outDir, sprintf('%s_%s.png', figTag, stamp)));
end

function buildMeanOverlay(boneLabel, F, V, meanPct, gMax, viewAngle, zoomFactor, cmap, ...
        inactiveColor, bnd, planeColor, planeAlpha, tol, figTag, outDir, stamp)
    fig = figure('Color','w','Position',[80 60 1100 850],'Renderer','opengl', ...
                 'Name',figTag,'NumberTitle','off');
    ax = axes('Parent',fig,'Position',[0.05 0.08 0.80 0.86]);
    hold(ax,'on'); axis(ax,'equal'); axis(ax,'vis3d'); axis(ax,'off');
    colors = scalarToFaceColors(meanPct, gMax, cmap, inactiveColor);
    patch(ax,'Faces',F,'Vertices',V,'FaceVertexCData',colors, ...
          'FaceColor','flat','EdgeColor','none','FaceLighting','gouraud', ...
          'AmbientStrength',0.5,'DiffuseStrength',0.6,'SpecularStrength',0.2);
    camlight(ax,'headlight'); lighting(ax,'gouraud'); material(ax,'dull');
    view(ax, viewAngle(1), viewAngle(2));
    axis(ax,'tight'); if zoomFactor ~= 1, camzoom(ax, zoomFactor); end
    axis(ax,'manual');
    if ~isempty(bnd)
        drawDividingPlane(ax, bnd.origin, bnd.sup, bnd.pa, V, planeColor, planeAlpha, 1.6);
        drawBoundaryLine(ax, bnd.origin, bnd.sup, V);
    end
    colormap(ax, cmap); caxis(ax,[0 gMax]);
    cb = colorbar(ax,'eastoutside');
    cb.Position = [0.88 0.12 0.025 0.76]; cb.FontSize = 14;
    cb.Label.String = '% of frames in contact'; cb.Label.FontSize = 15;
    rotate3d(ax,'on'); addViewButtons(fig, ax, viewAngle);
    savePng(fig, fullfile(outDir, sprintf('%s_%s.png', figTag, stamp)));
end

function buildCombinedMean(meanP, Fp, Vp, viewP, zoomP, bndP, meanF, Ff, Vf, viewF, zoomF, bndF, ...
        gMax, cmap, inactiveColor, planeColor, planeAlpha, tol, capFont, figTag, outDir, stamp)
    fig = figure('Color','w','Position',[40 60 1500 760],'Renderer','opengl', ...
                 'Name',figTag,'NumberTitle','off');
    ax1 = subplot(1,2,1);
    cP = scalarToFaceColors(meanP, gMax, cmap, inactiveColor);
    patch(ax1,'Faces',Fp,'Vertices',Vp,'FaceVertexCData',cP,'FaceColor','flat', ...
          'EdgeColor','none','FaceLighting','gouraud','AmbientStrength',0.5, ...
          'DiffuseStrength',0.6,'SpecularStrength',0.2);
    hold(ax1,'on'); axis(ax1,'equal'); axis(ax1,'off'); view(ax1,viewP(1),viewP(2));
    camlight(ax1,'headlight'); lighting(ax1,'gouraud');
    axis(ax1,'tight'); if zoomP ~= 1, camzoom(ax1, zoomP); end
    axis(ax1,'manual');
    if ~isempty(bndP)
        drawDividingPlane(ax1,bndP.origin,bndP.sup,bndP.pa,Vp,planeColor,planeAlpha,1.6);
        drawBoundaryLine(ax1,bndP.origin,bndP.sup,Vp);
    end
    title(ax1,'Patella','FontSize',capFont,'FontWeight','bold');
    ax2 = subplot(1,2,2);
    cF = scalarToFaceColors(meanF, gMax, cmap, inactiveColor);
    patch(ax2,'Faces',Ff,'Vertices',Vf,'FaceVertexCData',cF,'FaceColor','flat', ...
          'EdgeColor','none','FaceLighting','gouraud','AmbientStrength',0.5, ...
          'DiffuseStrength',0.6,'SpecularStrength',0.2);
    hold(ax2,'on'); axis(ax2,'equal'); axis(ax2,'off'); view(ax2,viewF(1),viewF(2));
    camlight(ax2,'headlight'); lighting(ax2,'gouraud');
    axis(ax2,'tight'); if zoomF ~= 1, camzoom(ax2, zoomF); end
    axis(ax2,'manual');
    if ~isempty(bndF)
        drawDividingPlane(ax2,bndF.origin,bndF.sup,bndF.pa,Vf,planeColor,planeAlpha,1.6);
        drawBoundaryLine(ax2,bndF.origin,bndF.sup,Vf);
    end
    title(ax2,'Femur (distal 30%)','FontSize',capFont,'FontWeight','bold');
    axCb = axes('Parent',fig,'Position',[0.93 0.12 0.02 0.76],'Visible','off');
    colormap(axCb,cmap); caxis(axCb,[0 gMax]);
    cb = colorbar(axCb,'eastoutside'); cb.Position=[0.93 0.12 0.022 0.76]; cb.FontSize=16;
    cb.Label.String='% of frames in contact'; cb.Label.FontSize=18;
    savePng(fig, fullfile(outDir, sprintf('%s_%s.png', figTag, stamp)));
end

function [Fs, Vs] = subsetMesh(F, V, faceMask)
    Fk = F(faceMask,:);
    used = unique(Fk(:));
    remap = zeros(size(V,1),1); remap(used) = 1:numel(used);
    Fs = remap(Fk);  Vs = V(used,:);
end

function drawDividingPlane(ax, origin, u, v, V, planeColor, planeAlpha, edgeWidth)
    du = (V - origin) * u(:);  dv = (V - origin) * v(:);
    Lu = 1.15 * max(abs(du));  Lv = 1.15 * max(abs(dv));
    c = [ origin + Lu*u + Lv*v; origin - Lu*u + Lv*v; ...
          origin - Lu*u - Lv*v; origin + Lu*u - Lv*v ];
    patch(ax,'Faces',[1 2 3 4],'Vertices',c,'FaceColor',planeColor, ...
          'FaceAlpha',planeAlpha,'EdgeColor',planeColor*0.4,'LineWidth',edgeWidth);
end

function drawBoundaryLine(ax, origin, supDir, V)
    d = (V - origin) * supDir(:);
    L = 1.05 * max(abs(d));
    p1 = origin - L*supDir;  p2 = origin + L*supDir;
    plot3(ax, [p1(1) p2(1)], [p1(2) p2(2)], [p1(3) p2(3)], ...
          'Color',[0 0 0], 'LineWidth', 3.5, 'Clipping','off');
end

function drawAxesAndLandmarks(ax, origin, ml, sup, pa, pMed, pLat, pProx, pDist, V)
    bb = max(V,[],1) - min(V,[],1);  L = 0.45 * mean(bb);
    quiver3(ax, origin(1),origin(2),origin(3), ml(1),ml(2),ml(3), L, 'Color',[0.6 0 0],'LineWidth',2,'MaxHeadSize',0.5);
    quiver3(ax, origin(1),origin(2),origin(3), sup(1),sup(2),sup(3), L, 'Color',[0 0.5 0],'LineWidth',2,'MaxHeadSize',0.5);
    quiver3(ax, origin(1),origin(2),origin(3), pa(1),pa(2),pa(3), L, 'Color',[0 0 0.6],'LineWidth',2,'MaxHeadSize',0.5);
    text(ax, origin(1)+L*ml(1), origin(2)+L*ml(2), origin(3)+L*ml(3), '  M\rightarrowL','Color',[0.6 0 0],'FontWeight','bold');
    text(ax, origin(1)+L*sup(1), origin(2)+L*sup(2), origin(3)+L*sup(3), '  S (sup)','Color',[0 0.5 0],'FontWeight','bold');
    text(ax, origin(1)+L*pa(1), origin(2)+L*pa(2), origin(3)+L*pa(3), '  P\rightarrowA','Color',[0 0 0.6],'FontWeight','bold');
    P = [pMed; pLat; pProx; pDist];
    plot3(ax, P(:,1),P(:,2),P(:,3), 'k.', 'MarkerSize', 18);
    plot3(ax, origin(1),origin(2),origin(3), 'kp', 'MarkerFaceColor','y','MarkerSize',14);
end

function drawAxes(ax, origin, ml, sup, pa, V)
    bb = max(V,[],1) - min(V,[],1);  L = 0.45 * mean(bb);
    quiver3(ax, origin(1),origin(2),origin(3), ml(1),ml(2),ml(3), L, 'Color',[0.6 0 0],'LineWidth',2,'MaxHeadSize',0.5);
    quiver3(ax, origin(1),origin(2),origin(3), sup(1),sup(2),sup(3), L, 'Color',[0 0.5 0],'LineWidth',2,'MaxHeadSize',0.5);
    quiver3(ax, origin(1),origin(2),origin(3), pa(1),pa(2),pa(3), L, 'Color',[0 0 0.6],'LineWidth',2,'MaxHeadSize',0.5);
    text(ax, origin(1)+L*ml(1), origin(2)+L*ml(2), origin(3)+L*ml(3), '  M\rightarrowL','Color',[0.6 0 0],'FontWeight','bold');
    text(ax, origin(1)+L*sup(1), origin(2)+L*sup(2), origin(3)+L*sup(3), '  S','Color',[0 0.5 0],'FontWeight','bold');
    text(ax, origin(1)+L*pa(1), origin(2)+L*pa(2), origin(3)+L*pa(3), '  P\rightarrowA','Color',[0 0 0.6],'FontWeight','bold');
end

function drawLandmarks(ax, P, origin)
    plot3(ax, P(:,1),P(:,2),P(:,3), 'k.', 'MarkerSize', 18);
    plot3(ax, origin(1),origin(2),origin(3), 'kp', 'MarkerFaceColor','y','MarkerSize',14);
end

function addViewButtons(fig, ax, defaultView)
    btnW=110; btnH=30; btnX=970; btnYstart=780; btnSpacing=38;
    views = { 'Anterior',[0 0]; 'Posterior',[180 0]; 'Lateral',[90 0]; ...
              'Medial',[-90 0]; 'Distal/Axial',[0 -90]; 'Proximal',[0 90]; ...
              'Default 3D',defaultView };
    for i = 1:size(views,1)
        uicontrol(fig,'Style','pushbutton','String',views{i,1}, ...
            'Position',[btnX, btnYstart-(i-1)*btnSpacing, btnW, btnH], ...
            'Callback',@(s,e) view(ax, views{i,2}(1), views{i,2}(2)));
    end
end

function savePng(fig, outPath)
    exportgraphics(fig, outPath, 'Resolution', 300, 'BackgroundColor','white');
    fprintf('Saved: %s\n', outPath);
end

function A = triAreas(F, V)
    v1=V(F(:,1),:); v2=V(F(:,2),:); v3=V(F(:,3),:);
    A = 0.5*sqrt(sum(cross(v2-v1, v3-v1, 2).^2, 2));
end

function u = unitVec(v)
    n = norm(v); if n == 0, n = 1; end
    u = v / n;
end

function p_anat = toAnat(p_tracker, trackerT_anat)
    ph = trackerT_anat \ [p_tracker(:); 1];
    p_anat = ph(1:3)';
end

function m = nanmaxpos(x)
    m = max(x, [], 'omitnan');
    if isempty(m) || ~isfinite(m) || m <= 0, m = 1; end
end

function faceColors = scalarToFaceColors(pct, pctMax, cmap, inactiveColor)
    nF = numel(pct);
    faceColors = repmat(inactiveColor, nF, 1);
    if pctMax <= 0, return; end
    active = ~isnan(pct) & pct > 0;
    if ~any(active), return; end
    idx = max(1, min(256, ceil((pct(active)/pctMax) * 256)));
    faceColors(active, :) = cmap(idx, :);
end