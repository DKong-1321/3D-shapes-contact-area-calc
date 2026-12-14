% PFcontact_perSpecimenSideBySide.m
% -------------------------------------------------------------------------
% Renders N specimens side-by-side at each of the six flexion-angle bins.
% No averaging, no alignment - each specimen is shown in its own anatomical
% frame at its own size.
%
% Reads the .mat produced by PFcontact_perSpecimenAngleBins.m.
% A specimen filter at the top lets you include only certain specimens.
%
% Outputs:
%   - Interactive N-panel figures per bone per angle, with view buttons.
%   - 2 static grid summary figures (one per bone).
%   - 1xN strip PNGs per specimen per bone (all flexion angles in one row).
%
% Colour scale: same across the panels per angle (specimens directly
% comparable at that flexion), independent between angles.
%
% Default view: femur shown posterior [180,0], patella shown 3D [35,20].
% -------------------------------------------------------------------------

clear; clc; close all;

%% ============================ SETTINGS ==================================

projectRoot = project_root();
if isempty(projectRoot), projectRoot = pwd; end

dataDir = fullfile(projectRoot, 'out_PFcontact', 'crossSpecimen');
outDir  = fullfile(projectRoot, 'out_PFcontact', 'crossSpecimen', 'figures_sideBySide');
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

% --- specimen filter: include only specimens whose stem CONTAINS any of
%     these substrings. Empty cell means include all. ----------------------
includeSpecimens = {'MMO-09', 'MMO-10','MMO-11'};

if ~isempty(includeSpecimens)
    keep = false(numel(spec), 1);
    for i = 1:numel(spec)
        for j = 1:numel(includeSpecimens)
            if contains(spec(i).stem, includeSpecimens{j})
                keep(i) = true; break;
            end
        end
    end
    fprintf('Specimen filter active. Keeping:\n');
    for i = find(keep)'
        fprintf('  - %s\n', spec(i).stem);
    end
    fprintf('Excluded:\n');
    for i = find(~keep)'
        fprintf('  - %s\n', spec(i).stem);
    end
    spec = spec(keep);
    assert(~isempty(spec), 'No specimens left after filter. Adjust includeSpecimens.');
end

nSpec = numel(spec);
nBins = numel(targetAngles_deg);
fprintf('\nSpecimens to render: %d, angle bins: %d\n', nSpec, nBins);
for s = 1:nSpec
    fprintf('  %d: %s (femur %d faces, patella %d faces)\n', ...
        s, spec(s).stem, size(spec(s).F_fem,1), size(spec(s).F_pat,1));
end

% --- visual style --------------------------------------------------------
inactiveColor = [0.85 0.85 0.85];
cmapName      = 'hot';
cmapInvert    = true;

% --- per-bone default view -----------------------------------------------
% Femur: posterior view (looking from behind the bone, trochlea visible)
% Patella: 3D oblique view (better at showing the articular surface)
defaultViewFem = [180, 0];
defaultViewPat = [ 35, 20];

stamp = datestr(now,'yyyymmdd_HHMMSS');

%% ============================ PER-ANGLE N-PANEL FIGURES =================
bonesToRender = {'fem','pat'};
boneLabels    = {'Femur','Patella'};

for boneIdx = 1:numel(bonesToRender)
    boneTag   = bonesToRender{boneIdx};
    boneLabel = boneLabels{boneIdx};

    % pick default view per bone
    if strcmp(boneTag,'fem'), defaultView = defaultViewFem;
    else,                     defaultView = defaultViewPat;
    end

    for b = 1:nBins
        ang = targetAngles_deg(b);

        Fs = cell(nSpec,1); Vs = cell(nSpec,1); pcts = cell(nSpec,1);
        labels = cell(nSpec,1);
        for s = 1:nSpec
            if strcmp(boneTag, 'fem')
                Fs{s}   = spec(s).F_fem;
                Vs{s}   = spec(s).V_fem;
                pcts{s} = spec(s).bins(b).pct_fem;
            else
                Fs{s}   = spec(s).F_pat;
                Vs{s}   = spec(s).V_pat;
                pcts{s} = spec(s).bins(b).pct_pat;
            end
            tok = regexp(spec(s).stem, 'MMO-\d+', 'match', 'once');
            if isempty(tok), tok = sprintf('Spec%d', s); end
            labels{s} = tok;
        end

        % shared colour scale across the panels for this angle
        pctMaxShared = 0;
        for s = 1:nSpec
            if ~isempty(pcts{s})
                m = max(pcts{s}, [], 'omitnan');
                if ~isempty(m) && m > pctMaxShared, pctMaxShared = m; end
            end
        end
        if pctMaxShared <= 0, pctMaxShared = 1; end

        figName = sprintf('SideBySide_%s_%03ddeg', boneLabel, ang);
        fig = buildNPanelInteractive(Fs, Vs, pcts, labels, pctMaxShared, ...
            sprintf('%s | per-specimen | flexion %d +/- %.1f deg | tol %.2f mm', ...
                    boneLabel, ang, binHalfWidth_deg, tol), ...
            cmapName, cmapInvert, inactiveColor, defaultView, figName);

        outPng = fullfile(outDir, sprintf('%s_%s.png', figName, stamp));
        exportgraphics(fig, outPng, 'Resolution', 300, 'BackgroundColor','white');
        fprintf('Saved: %s\n', outPng);
    end
end

%% ============================ STATIC GRID SUMMARIES =====================
cmap = feval(cmapName, 256);
if cmapInvert, cmap = flipud(cmap); end

for boneIdx = 1:numel(bonesToRender)
    boneTag   = bonesToRender{boneIdx};
    boneLabel = boneLabels{boneIdx};

    % pick default view per bone for the grid
    if strcmp(boneTag,'fem'), defaultView = defaultViewFem;
    else,                     defaultView = defaultViewPat;
    end

    figG = figure('Color','w','Position',[20 20 2000 950], ...
                  'Name', sprintf('Grid_%s', boneLabel));

    pctMaxPerBin = zeros(1, nBins);
    for b = 1:nBins
        m = 0;
        for s = 1:nSpec
            if strcmp(boneTag,'fem'), p = spec(s).bins(b).pct_fem;
            else,                     p = spec(s).bins(b).pct_pat; end
            mm = max(p, [], 'omitnan');
            if ~isempty(mm) && mm > m, m = mm; end
        end
        if m <= 0, m = 1; end
        pctMaxPerBin(b) = m;
    end

    for s = 1:nSpec
        for b = 1:nBins
            subplot(nSpec, nBins, (s-1)*nBins + b);
            if strcmp(boneTag,'fem')
                F = spec(s).F_fem; V = spec(s).V_fem;
                p = spec(s).bins(b).pct_fem;
            else
                F = spec(s).F_pat; V = spec(s).V_pat;
                p = spec(s).bins(b).pct_pat;
            end
            faceColors = scalarToFaceColors(p, pctMaxPerBin(b), cmap, inactiveColor);
            patch('Faces',F, 'Vertices',V, ...
                  'FaceVertexCData', faceColors, ...
                  'FaceColor','flat', 'EdgeColor','none', ...
                  'FaceLighting','gouraud', ...
                  'AmbientStrength',0.5, 'DiffuseStrength',0.6, ...
                  'SpecularStrength',0.2);
            axis equal; axis off;
            view(defaultView); camlight headlight; lighting gouraud;
            if s == 1
                title(sprintf('%d deg', targetAngles_deg(b)), 'FontSize', 11);
            end
            if b == 1
                tok = regexp(spec(s).stem, 'MMO-\d+', 'match', 'once');
                if isempty(tok), tok = sprintf('Spec%d', s); end
                yh = ylabel(tok, 'FontSize', 11, 'FontWeight','bold', ...
                    'Visible','on','Rotation',90);
                set(gca, 'YLabel', yh);
            end
        end
    end

    sgtitle(sprintf('%s | per-specimen contact frequency | tol %.2f mm', ...
        boneLabel, tol), 'FontSize', 13);

    outPng = fullfile(outDir, sprintf('Grid_%s_%s.png', boneLabel, stamp));
    exportgraphics(figG, outPng, 'Resolution', 300, 'BackgroundColor','white');
    fprintf('Saved grid: %s\n', outPng);
end

%% ============================ PER-SPECIMEN 1xN STRIPS ===================
% One PNG per (bone, specimen), showing the specimen's contact at all
% angle bins side-by-side in a single row. Colour scale is per-strip
% (uses this specimen's own max so faint patterns stay visible).

for boneIdx = 1:numel(bonesToRender)
    boneTag   = bonesToRender{boneIdx};
    boneLabel = boneLabels{boneIdx};

    if strcmp(boneTag,'fem'), defaultView = defaultViewFem;
    else,                     defaultView = defaultViewPat;
    end

    for s = 1:nSpec
        if strcmp(boneTag,'fem')
            F = spec(s).F_fem; V = spec(s).V_fem;
        else
            F = spec(s).F_pat; V = spec(s).V_pat;
        end

        % shared colour scale across this specimen's row
        pctMaxRow = 0;
        for b = 1:nBins
            if strcmp(boneTag,'fem'), p = spec(s).bins(b).pct_fem;
            else,                     p = spec(s).bins(b).pct_pat; end
            m = max(p, [], 'omitnan');
            if ~isempty(m) && m > pctMaxRow, pctMaxRow = m; end
        end
        if pctMaxRow <= 0, pctMaxRow = 1; end

        tok = regexp(spec(s).stem, 'MMO-\d+', 'match', 'once');
        if isempty(tok), tok = sprintf('Spec%d', s); end

        figS = figure('Color','w', ...
            'Position',[20 60 350*nBins 500], ...
            'Name', sprintf('Strip_%s_%s', boneLabel, tok), ...
            'NumberTitle','off');

        for b = 1:nBins
            subplot(1, nBins, b);
            if strcmp(boneTag,'fem'), p = spec(s).bins(b).pct_fem;
            else,                     p = spec(s).bins(b).pct_pat; end
            faceColors = scalarToFaceColors(p, pctMaxRow, cmap, inactiveColor);
            patch('Faces',F, 'Vertices',V, ...
                  'FaceVertexCData', faceColors, ...
                  'FaceColor','flat', 'EdgeColor','none', ...
                  'FaceLighting','gouraud', ...
                  'AmbientStrength',0.5, 'DiffuseStrength',0.6, ...
                  'SpecularStrength',0.2);
            axis equal; axis off;
            view(defaultView); camlight headlight; lighting gouraud;
            title(sprintf('%d deg', targetAngles_deg(b)), 'FontSize', 11);
        end

        % shared colourbar on the right
        axCb = axes('Parent', figS, 'Position', [0.94 0.15 0.012 0.7], 'Visible','off');
        colormap(axCb, cmap); caxis(axCb, [0 pctMaxRow]);
        cb = colorbar(axCb, 'eastoutside');
        cb.Label.String = '% of frames in contact';
        cb.Label.FontSize = 11;
        set(axCb,'Visible','off');

        sgtitle(sprintf('%s | %s | contact frequency across flexion | tol %.2f mm', ...
            boneLabel, tok, tol), 'FontSize', 13, 'FontWeight','bold');

        outPng = fullfile(outDir, sprintf('Strip_%s_%s_%s.png', ...
            boneLabel, tok, stamp));
        exportgraphics(figS, outPng, 'Resolution', 300, 'BackgroundColor','white');
        fprintf('Saved strip: %s\n', outPng);
    end
end

fprintf('\nAll done.\n');


%% =========================================================================
%% LOCAL FUNCTIONS
%% =========================================================================

function fig = buildNPanelInteractive(Fs, Vs, pcts, labels, pctMax, ...
                                      titleStr, cmapName, cmapInvert, ...
                                      inactiveColor, defaultView, figName)

    nSpec = numel(Fs);

    % --- dynamic panel layout based on number of specimens ---
    panelWidth  = 0.28;
    gap         = 0.02;
    totalW      = nSpec * panelWidth + (nSpec - 1) * gap;
    leftStart   = (1 - totalW - 0.10) / 2;   % leave 10% on right for buttons
    if leftStart < 0.03, leftStart = 0.03; end
    panelHeight = 0.78;

    % --- figure size scales with number of panels ---
    figWidth = 600 + 500 * nSpec;
    fig = figure('Color','w','Position',[40 60 figWidth 700], ...
                 'Renderer','opengl', 'Name', figName, 'NumberTitle','off');

    cmap = feval(cmapName, 256); if cmapInvert, cmap = flipud(cmap); end

    axs = gobjects(nSpec,1);

    for s = 1:nSpec
        leftPos = leftStart + (s-1) * (panelWidth + gap);
        ax = axes('Parent', fig, ...
                  'Position', [leftPos, 0.10, panelWidth, panelHeight]);
        hold(ax,'on'); axis(ax,'equal'); axis(ax,'off');

        faceColors = scalarToFaceColors(pcts{s}, pctMax, cmap, inactiveColor);
        patch(ax, 'Faces',Fs{s}, 'Vertices',Vs{s}, ...
              'FaceVertexCData', faceColors, ...
              'FaceColor','flat', 'EdgeColor','none', ...
              'FaceLighting','gouraud', ...
              'AmbientStrength',0.5, 'DiffuseStrength',0.6, ...
              'SpecularStrength',0.2);

        camlight(ax,'headlight'); lighting(ax,'gouraud'); material(ax,'dull');
        title(ax, labels{s}, 'FontSize', 12, 'FontWeight','bold');
        view(ax, defaultView(1), defaultView(2));
        rotate3d(ax, 'on');
        axs(s) = ax;
    end

    % shared colourbar on the right of the last panel
    cbLeft = leftStart + nSpec * (panelWidth + gap) - gap + 0.01;
    if cbLeft > 0.88, cbLeft = 0.88; end
    axCb = axes('Parent', fig, 'Position', [cbLeft 0.10 0.012 0.78], 'Visible','off');
    colormap(axCb, cmap); caxis(axCb, [0 pctMax]);
    cb = colorbar(axCb, 'eastoutside');
    cb.Label.String = '% of frames in contact';
    cb.Label.FontSize = 11;
    set(axCb,'Visible','off');

    % overall title
    annotation('textbox',[0 0.92 1 0.06], 'String', titleStr, ...
        'EdgeColor','none', 'HorizontalAlignment','center', ...
        'FontSize', 12, 'FontWeight','bold');

    % --- view-preset buttons (snap ALL panels to same view) ---
    btnW = 110; btnH = 30;
    btnX = figWidth - btnW - 20;
    btnYstart = 620; btnSpacing = 38;
    views = { ...
        'Anterior',     [  0,  0]; ...
        'Posterior',    [180,  0]; ...
        'Lateral',      [ 90,  0]; ...
        'Medial',       [-90,  0]; ...
        'Distal/Axial', [  0,-90]; ...
        'Proximal',     [  0, 90]; ...
        'Default',      defaultView };
    for i = 1:size(views,1)
        uicontrol(fig, 'Style','pushbutton', 'String', views{i,1}, ...
            'Position', [btnX, btnYstart - (i-1)*btnSpacing, btnW, btnH], ...
            'Callback', @(src,evt) setAllViews(axs, views{i,2}));
    end
    uicontrol(fig, 'Style','pushbutton', ...
        'String','Save view (300 dpi)', ...
        'BackgroundColor', [0.85 1.0 0.85], 'FontWeight','bold', ...
        'Position', [btnX, btnYstart - size(views,1)*btnSpacing - 10, btnW, btnH], ...
        'Callback', @(src,evt) saveCurrentView(fig, axs(1), figName));
end

function setAllViews(axs, v)
    for k = 1:numel(axs)
        if isvalid(axs(k)), view(axs(k), v(1), v(2)); end
    end
end

function saveCurrentView(fig, refAx, figName)
    [az, el] = view(refAx);
    stamp = datestr(now,'yyyymmdd_HHMMSS');
    outDir = fullfile(pwd, 'out_PFcontact', 'crossSpecimen', 'figures_sideBySide');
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