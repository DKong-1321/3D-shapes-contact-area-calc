% PFcontact_averageAcrossSpecimens_for_poster.m
% -------------------------------------------------------------------------
% POSTER version of the cross-specimen AVERAGE heatmap.
% Same averaging maths as PFcontact_averageAcrossSpecimens.m (maps MMO-10
% and MMO-11 onto MMO-09's faces via nearest-centroid, averages per face),
% but renders ONE combined figure:
%   - top row:    averaged patella, all flexion bins
%   - bottom row: averaged femur (zoomed onto distal contact region)
%   - shared colourbar on the right
% Big poster fonts, title in its own band, angle headings in their own band.
% -------------------------------------------------------------------------

clear; clc; close all;

%% ============================ SETTINGS ==================================
projectRoot = project_root();
if isempty(projectRoot), projectRoot = pwd; end

dataDir = fullfile(projectRoot, 'out_PFcontact', 'crossSpecimen');
outDir  = fullfile(projectRoot, 'out_PFcontact', 'crossSpecimen', 'figures');
if ~exist(outDir,'dir'), mkdir(outDir); end

% --- input .mat: latest per-specimen bins ---
files = dir(fullfile(dataDir, 'contactBins_3specimens_*.mat'));
assert(~isempty(files), 'No combined .mat found. Run Script A first.');
[~, ix] = max([files.datenum]);
inputMat = fullfile(files(ix).folder, files(ix).name);
fprintf('Loading: %s\n', inputMat);
S = load(inputMat);
spec             = S.spec;
targetAngles_deg = S.targetAngles_deg;
binHalfWidth_deg = S.binHalfWidth_deg;
tol              = S.tol;

refSpecimenIdx         = 1;          % MMO-09 is the template
applySizeNormalisation = true;
maxMatchDist_mm        = 12;

% Visual style
inactiveColor = [0.85 0.85 0.85];
cmapName      = 'hot';
cmapInvert    = true;
cmap = feval(cmapName, 256);
if cmapInvert, cmap = flipud(cmap); end

defaultViewPat = [ 35, 20];
defaultViewFem = [180,  0];

% ============ POSTER FONT SETTINGS ============
posterFont.suptitle   = 42;
posterFont.angleLabel = 36;
posterFont.rowLabel   = 38;
posterFont.cbLabel    = 36;
posterFont.cbTick     = 30;
posterFont.weight     = 'bold';
% ==============================================

% ============ FEMUR ZOOM ============
femurZoomFrac = 0.40;     % keep bottom 40% of femur Z range (distal)
zoomPadFrac   = 0.08;
% ====================================

stamp = datestr(now,'yyyymmdd_HHMMSS');

nSpec = numel(spec);
nBins = numel(targetAngles_deg);

%% ============================ REFERENCE BONE ============================
F_refFem = spec(refSpecimenIdx).F_fem;  V_refFem = spec(refSpecimenIdx).V_fem;
F_refPat = spec(refSpecimenIdx).F_pat;  V_refPat = spec(refSpecimenIdx).V_pat;
cRefFem  = spec(refSpecimenIdx).cFem_body;
cRefPat  = spec(refSpecimenIdx).cPat_body;
nF_refFem = size(F_refFem,1);
nF_refPat = size(F_refPat,1);

bbFem_ref = max(V_refFem,[],1) - min(V_refFem,[],1);
bbPat_ref = max(V_refPat,[],1) - min(V_refPat,[],1);

%% ============================ ALIGN (optional rescale) ==================
cFem_aligned = cell(nSpec,1);
cPat_aligned = cell(nSpec,1);
for s = 1:nSpec
    cF = spec(s).cFem_body;
    cP = spec(s).cPat_body;
    if applySizeNormalisation && s ~= refSpecimenIdx
        Vfem = spec(s).V_fem;  Vpat = spec(s).V_pat;
        bbFem = max(Vfem,[],1) - min(Vfem,[],1);
        bbPat = max(Vpat,[],1) - min(Vpat,[],1);
        sFem = mean(bbFem_ref ./ max(bbFem, eps));
        sPat = mean(bbPat_ref ./ max(bbPat, eps));
        cF = (cF - mean(cF,1)) * sFem + mean(cRefFem,1);
        cP = (cP - mean(cP,1)) * sPat + mean(cRefPat,1);
        fprintf('  %s: size-norm scale femur=%.3f patella=%.3f\n', spec(s).stem, sFem, sPat);
    end
    cFem_aligned{s} = cF;
    cPat_aligned{s} = cP;
end

%% ============================ NEAREST-FACE MAPPING ======================
mapFem = cell(nSpec,1);  mapPat = cell(nSpec,1);
distFem = cell(nSpec,1); distPat = cell(nSpec,1);
for s = 1:nSpec
    if s == refSpecimenIdx
        mapFem{s} = (1:nF_refFem)';  mapPat{s} = (1:nF_refPat)';
        distFem{s} = zeros(nF_refFem,1); distPat{s} = zeros(nF_refPat,1);
        continue;
    end
    treeFem = KDTreeSearcher(cFem_aligned{s});
    treePat = KDTreeSearcher(cPat_aligned{s});
    [iF, dF] = knnsearch(treeFem, cRefFem, 'K', 1);
    [iP, dP] = knnsearch(treePat, cRefPat, 'K', 1);
    mapFem{s}=iF; mapPat{s}=iP; distFem{s}=dF; distPat{s}=dP;
end

%% ============================ AVERAGE ACROSS SPECIMENS ==================
avgFem = zeros(nF_refFem, nBins);
avgPat = zeros(nF_refPat, nBins);
for b = 1:nBins
    sumF = zeros(nF_refFem,1); cntF = zeros(nF_refFem,1);
    sumP = zeros(nF_refPat,1); cntP = zeros(nF_refPat,1);
    for s = 1:nSpec
        if isempty(spec(s).bins(b).pct_fem) || spec(s).bins(b).n_frames == 0
            continue;
        end
        pctF = spec(s).bins(b).pct_fem(:);
        pctP = spec(s).bins(b).pct_pat(:);
        mappedF = pctF(mapFem{s});
        mappedP = pctP(mapPat{s});
        okF = distFem{s} <= maxMatchDist_mm;
        okP = distPat{s} <= maxMatchDist_mm;
        sumF(okF) = sumF(okF) + mappedF(okF); cntF(okF) = cntF(okF) + 1;
        sumP(okP) = sumP(okP) + mappedP(okP); cntP(okP) = cntP(okP) + 1;
    end
    avgFem(:,b) = sumF ./ max(cntF,1); avgFem(cntF==0,b) = NaN;
    avgPat(:,b) = sumP ./ max(cntP,1); avgPat(cntP==0,b) = NaN;
end

% Shared colour scale across both bones / all bins
pctMaxRow = max([max(avgFem(:),[],'omitnan'), max(avgPat(:),[],'omitnan')]);
if isempty(pctMaxRow) || pctMaxRow <= 0, pctMaxRow = 1; end

%% ============== Femur zoom limits (distal portion) ======================
zRangeFem = [min(V_refFem(:,3)), max(V_refFem(:,3))];
zSpan = diff(zRangeFem);
zKeepMax = zRangeFem(1) + femurZoomFrac * zSpan;
inZone = V_refFem(:,3) <= zKeepMax;
femBox_x = [min(V_refFem(inZone,1)), max(V_refFem(inZone,1))];
femBox_y = [min(V_refFem(inZone,2)), max(V_refFem(inZone,2))];
femBox_z = [zRangeFem(1), zKeepMax];
padX = zoomPadFrac*diff(femBox_x); padY = zoomPadFrac*diff(femBox_y); padZ = zoomPadFrac*diff(femBox_z);
femBox_x = femBox_x + [-padX,padX];
femBox_y = femBox_y + [-padY,padY];
femBox_z = femBox_z + [-padZ,padZ];

%% ============================ BUILD FIGURE ==============================
panelPx = 550;
figW = panelPx * nBins;
figH = 1300;
figS = figure('Color','w', 'Position',[20 60 figW figH], ...
    'Name','AvgHeatmap_combined_poster', 'NumberTitle','off');

titleBand    = 0.10;
angleBand    = 0.05;
bottomMargin = 0.04;
leftMargin   = 0.06;
rightMargin  = 0.13;
gapX         = 0.002;
rowGapY      = 0.02;

availableH = 1 - titleBand - angleBand - bottomMargin;
availableW = 1 - leftMargin - rightMargin;
panelW = (availableW - (nBins-1)*gapX) / nBins;
panelH = (availableH - rowGapY) / 2;

row1Y = bottomMargin + panelH + rowGapY;   % patella top
row2Y = bottomMargin;                       % femur bottom
angleHeadingY = row1Y + panelH + 0.005;

% ---------- Top row: PATELLA (averaged) ----------
for b = 1:nBins
    leftPos = leftMargin + (b-1)*(panelW + gapX);
    ax = axes('Parent', figS, 'Position', [leftPos, row1Y, panelW, panelH]);
    faceColors = scalarToFaceColors(avgPat(:,b), pctMaxRow, cmap, inactiveColor);
    patch(ax, 'Faces',F_refPat, 'Vertices',V_refPat, ...
          'FaceVertexCData', faceColors, 'FaceColor','flat', 'EdgeColor','none', ...
          'FaceLighting','gouraud','AmbientStrength',0.5,'DiffuseStrength',0.6,'SpecularStrength',0.2);
    axis(ax,'equal'); axis(ax,'off');
    view(ax, defaultViewPat); camlight(ax,'headlight'); lighting(ax,'gouraud');
end

% ---------- Angle headings ----------
for b = 1:nBins
    leftPos = leftMargin + (b-1)*(panelW + gapX);
    annotation(figS, 'textbox', [leftPos, angleHeadingY, panelW, 0.04], ...
        'String', sprintf('%d°', targetAngles_deg(b)), 'EdgeColor','none', ...
        'HorizontalAlignment','center', 'VerticalAlignment','middle', ...
        'FontSize', posterFont.angleLabel, 'FontWeight', posterFont.weight);
end

% ---------- Bottom row: FEMUR (averaged, zoomed) ----------
for b = 1:nBins
    leftPos = leftMargin + (b-1)*(panelW + gapX);
    ax = axes('Parent', figS, 'Position', [leftPos, row2Y, panelW, panelH]);
    faceColors = scalarToFaceColors(avgFem(:,b), pctMaxRow, cmap, inactiveColor);
    patch(ax, 'Faces',F_refFem, 'Vertices',V_refFem, ...
          'FaceVertexCData', faceColors, 'FaceColor','flat', 'EdgeColor','none', ...
          'FaceLighting','gouraud','AmbientStrength',0.5,'DiffuseStrength',0.6,'SpecularStrength',0.2);
    axis(ax,'equal'); axis(ax,'off');
    view(ax, defaultViewFem); camlight(ax,'headlight'); lighting(ax,'gouraud');
    xlim(ax, femBox_x); ylim(ax, femBox_y); zlim(ax, femBox_z);
end

% ---------- Row labels ----------
annotation(figS, 'textbox', [0.005 row1Y 0.045 panelH], 'String','Patella', ...
    'EdgeColor','none','HorizontalAlignment','center','VerticalAlignment','middle', ...
    'FontSize', posterFont.rowLabel, 'FontWeight', posterFont.weight, 'Rotation',90);
annotation(figS, 'textbox', [0.005 row2Y 0.045 panelH], 'String','Femur', ...
    'EdgeColor','none','HorizontalAlignment','center','VerticalAlignment','middle', ...
    'FontSize', posterFont.rowLabel, 'FontWeight', posterFont.weight, 'Rotation',90);

% ---------- Shared colourbar ----------
cbLeft = 1 - rightMargin + 0.015;
axCb = axes('Parent', figS, 'Position', [cbLeft, bottomMargin, 0.022, availableH], 'Visible','off');
colormap(axCb, cmap); caxis(axCb, [0 pctMaxRow]);
cb = colorbar(axCb, 'eastoutside');
cb.Label.String     = '% of frames in contact';
cb.Label.FontSize   = posterFont.cbLabel;
cb.Label.FontWeight = posterFont.weight;
cb.FontSize         = posterFont.cbTick;
cb.LineWidth        = 2.0;
set(axCb,'Visible','off');


%% ============================ SAVE ======================================
outPng = fullfile(outDir, sprintf('AvgHeatmap_combined_for_poster_%s.png', stamp));
exportgraphics(figS, outPng, 'Resolution', 300, 'BackgroundColor','white');
fprintf('\nSaved: %s\n', outPng);


%% =========================================================================
%% LOCAL FUNCTIONS
%% =========================================================================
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