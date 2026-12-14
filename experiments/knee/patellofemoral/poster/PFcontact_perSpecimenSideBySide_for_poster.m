% PFcontact_perSpecimenSideBySide_for_poster.m
% -------------------------------------------------------------------------
% POSTER version: single combined figure for MMO-09 with:
%   - top row:    patella, all flexion bins
%   - bottom row: femur (zoomed onto distal half / contact region)
%   - shared colourbar on the right
% Fixed layout: title sits above the panels (no overlap), tighter spacing
% between bins, femur zoomed to the contact region.
% -------------------------------------------------------------------------

clear; clc; close all;

%% ============================ SETTINGS ==================================
projectRoot = project_root();
if isempty(projectRoot), projectRoot = pwd; end

dataDir = fullfile(projectRoot, 'out_PFcontact', 'crossSpecimen');
outDir  = fullfile(projectRoot, 'out_PFcontact', 'crossSpecimen', 'figures_sideBySide');
if ~exist(outDir,'dir'), mkdir(outDir); end

includeSpecimens = {'MMO-09'};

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

keep = false(numel(spec),1);
for i = 1:numel(spec)
    for j = 1:numel(includeSpecimens)
        if contains(spec(i).stem, includeSpecimens{j})
            keep(i) = true; break;
        end
    end
end
spec = spec(keep);
assert(~isempty(spec), 'MMO-09 not found.');
fprintf('Rendering for: %s\n', spec(1).stem);

nBins = numel(targetAngles_deg);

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
% Keep only the lower (distal) portion of the femur for plotting.
% femurZoomFrac = 0.4 means the bottom 40% of Z range is shown.
femurZoomFrac = 0.40;
zoomPadFrac   = 0.08;     % small padding around the kept region
% ====================================

stamp = datestr(now,'yyyymmdd_HHMMSS');

%% ============================ PULL DATA =================================
s = 1;
F_pat = spec(s).F_pat; V_pat = spec(s).V_pat;
F_fem = spec(s).F_fem; V_fem = spec(s).V_fem;

% Shared colour scale across BOTH rows
pctMaxRow = 0;
for b = 1:nBins
    m1 = max(spec(s).bins(b).pct_pat, [], 'omitnan');
    m2 = max(spec(s).bins(b).pct_fem, [], 'omitnan');
    if ~isempty(m1) && m1 > pctMaxRow, pctMaxRow = m1; end
    if ~isempty(m2) && m2 > pctMaxRow, pctMaxRow = m2; end
end
if pctMaxRow <= 0, pctMaxRow = 1; end

tok = regexp(spec(s).stem, 'MMO-\d+', 'match', 'once');
if isempty(tok), tok = 'Spec1'; end

%% ============== Determine femur zoom axis limits ========================
% The femur view is [180, 0] (posterior), so we're looking along +X.
% "Distal" is the end with lower Z values (the bottom of the bone in
% anatomical position) — keep the lowest fraction of Z range.
% This gives us a tight crop around the trochlea / condyles.
zRangeFem = [min(V_fem(:,3)), max(V_fem(:,3))];
zSpan = diff(zRangeFem);
zKeepMax = zRangeFem(1) + femurZoomFrac * zSpan;
inZone = V_fem(:,3) <= zKeepMax;
femBox_x = [min(V_fem(inZone,1)), max(V_fem(inZone,1))];
femBox_y = [min(V_fem(inZone,2)), max(V_fem(inZone,2))];
femBox_z = [zRangeFem(1), zKeepMax];

padX = zoomPadFrac * diff(femBox_x);
padY = zoomPadFrac * diff(femBox_y);
padZ = zoomPadFrac * diff(femBox_z);
femBox_x = femBox_x + [-padX, padX];
femBox_y = femBox_y + [-padY, padY];
femBox_z = femBox_z + [-padZ, padZ];

%% ============================ BUILD FIGURE ==============================
% Narrower per-panel width to make the row less wide
panelPx = 550;            % was 700
figW = panelPx * nBins;
figH = 1300;
figS = figure('Color','w', 'Position', [20 60 figW figH], ...
    'Name', sprintf('Combined_%s_poster', tok), 'NumberTitle','off');

% Layout (normalised). Title gets its own band at the top so it can't
% collide with the angle headings.
titleBand    = 0.10;          % height reserved for super-title
angleBand    = 0.05;          % height reserved for angle headings ("0deg" etc)
bottomMargin = 0.04;
leftMargin   = 0.06;
rightMargin  = 0.13;          % space for colourbar
gapX         = 0.002;         % was 0.005 — tighter inter-panel
rowGapY      = 0.02;

availableH = 1 - titleBand - angleBand - bottomMargin;
availableW = 1 - leftMargin - rightMargin;
panelW     = (availableW - (nBins-1)*gapX) / nBins;
panelH     = (availableH - rowGapY) / 2;

% Row Y positions (in figure-normalised units)
row1Y = bottomMargin + panelH + rowGapY;   % patella (top)
row2Y = bottomMargin;                       % femur (bottom)

% Top of patella row = where angle headings go
angleHeadingY = row1Y + panelH + 0.005;

% ---------- Top row: PATELLA ----------
for b = 1:nBins
    leftPos = leftMargin + (b-1)*(panelW + gapX);
    ax = axes('Parent', figS, 'Position', [leftPos, row1Y, panelW, panelH]);
    p = spec(s).bins(b).pct_pat;
    faceColors = scalarToFaceColors(p, pctMaxRow, cmap, inactiveColor);
    patch(ax, 'Faces',F_pat, 'Vertices',V_pat, ...
          'FaceVertexCData', faceColors, ...
          'FaceColor','flat', 'EdgeColor','none', ...
          'FaceLighting','gouraud', ...
          'AmbientStrength',0.5, 'DiffuseStrength',0.6, ...
          'SpecularStrength',0.2);
    axis(ax,'equal'); axis(ax,'off');
    view(ax, defaultViewPat); camlight(ax,'headlight'); lighting(ax,'gouraud');
end

% ---------- Angle headings as text annotations above the top row ----------
for b = 1:nBins
    leftPos = leftMargin + (b-1)*(panelW + gapX);
    annotation(figS, 'textbox', ...
        [leftPos, angleHeadingY, panelW, 0.04], ...
        'String', sprintf('%d°', targetAngles_deg(b)), ...
        'EdgeColor', 'none', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'FontSize', posterFont.angleLabel, 'FontWeight', posterFont.weight);
end

% ---------- Bottom row: FEMUR (ZOOMED) ----------
for b = 1:nBins
    leftPos = leftMargin + (b-1)*(panelW + gapX);
    ax = axes('Parent', figS, 'Position', [leftPos, row2Y, panelW, panelH]);
    p = spec(s).bins(b).pct_fem;
    faceColors = scalarToFaceColors(p, pctMaxRow, cmap, inactiveColor);
    patch(ax, 'Faces',F_fem, 'Vertices',V_fem, ...
          'FaceVertexCData', faceColors, ...
          'FaceColor','flat', 'EdgeColor','none', ...
          'FaceLighting','gouraud', ...
          'AmbientStrength',0.5, 'DiffuseStrength',0.6, ...
          'SpecularStrength',0.2);
    axis(ax,'equal'); axis(ax,'off');
    view(ax, defaultViewFem); camlight(ax,'headlight'); lighting(ax,'gouraud');
    % Apply the zoom box (this crops the visible area, not the geometry)
    xlim(ax, femBox_x);
    ylim(ax, femBox_y);
    zlim(ax, femBox_z);
end

% ---------- Row labels on the left ----------
annotation(figS, 'textbox', [0.005 row1Y 0.045 panelH], ...
    'String', 'Patella', 'EdgeColor', 'none', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'FontSize', posterFont.rowLabel, 'FontWeight', posterFont.weight, ...
    'Rotation', 90);

annotation(figS, 'textbox', [0.005 row2Y 0.045 panelH], ...
    'String', 'Femur', 'EdgeColor', 'none', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'FontSize', posterFont.rowLabel, 'FontWeight', posterFont.weight, ...
    'Rotation', 90);

% ---------- Shared colourbar on the right ----------
cbLeft   = 1 - rightMargin + 0.015;
cbBottom = bottomMargin;
cbHeight = availableH;
axCb = axes('Parent', figS, 'Position', [cbLeft, cbBottom, 0.022, cbHeight], ...
    'Visible','off');
colormap(axCb, cmap); caxis(axCb, [0 pctMaxRow]);
cb = colorbar(axCb, 'eastoutside');
cb.Label.String     = '% of frames in contact';
cb.Label.FontSize   = posterFont.cbLabel;
cb.Label.FontWeight = posterFont.weight;
cb.FontSize         = posterFont.cbTick;
cb.LineWidth        = 2.0;
set(axCb, 'Visible', 'off');


%% ============================ SAVE ======================================
outPng = fullfile(outDir, sprintf('PFcontact_combined_%s_for_poster_%s.png', tok, stamp));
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