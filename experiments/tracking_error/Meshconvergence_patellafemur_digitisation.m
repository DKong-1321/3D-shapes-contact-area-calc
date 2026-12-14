% Meshconvergence_patellafemur_digitisation.m  (POSTER VERSION, DIGITISATION TRANSFORM)
% -------------------------------------------------------------------------
% Identical mesh-convergence machinery to Meshconvergence_patellafemur.m
% (poster fonts/lines, iterative midpoint refinement of the contact zone,
% honest red-face area, convergence on |dA%|, % of analytical, etc.) BUT:
%
%   * The manual transform is REMOVED. No master/slave rotations, no initial
%     XY/Z placement, no Z-axis offset sweep, no penetration depth.
%   * Instead we LOAD error.mat and apply the fully-composed kinematic
%     frame-1 transforms produced by the optical-tracking pipeline, exactly
%     as in analyse_digitisation_error.m (Path A):
%         femur (master) : trajList(idx).Transform.gTfi(:,:,1)
%         tibia (slave)  : trajList(idx).Transform.gTti(:,:,1)
%     where idx = staticPosition + trajPerSession*(r-1)   (Static traj of session r).
%   * The convergence is run ACROSS THE FOUR SESSIONS, WITH RUN 1 EXCLUDED
%     (i.e. sessions 2,3,4,5). One independent convergence study per session,
%     plus aggregate overlay + summary across the four sessions.
%
% Everything downstream of the placement (contact function, tol, convergence
% criteria, plotting style, outputs) is unchanged from the poster script.
% -------------------------------------------------------------------------

clear; clc; close all;

%% =========================== USER SETTINGS ============================
projectRoot = project_root();
if isempty(projectRoot), projectRoot = pwd; end

% --- .mat with the digitisation / kinematic transforms ---
matFile = 'error.mat';

% --- STLs ---
% The kinematic transforms (gTfi/gTti) are RIGID, so they place whichever
% triangulation of the same part you give them. We therefore keep the
% ORIGINAL POSTER slave mesh (coarse Tibia_Top_Final.STL) so the convergence
% starts from a coarse mean edge length (~14 mm) and actually has something to
% refine — rather than the already-fine 'finalfinal' remesh (~2 mm).
% NOTE: both tibia STLs must share the same local frame/origin for gTti to
% align correctly; they're the same part exported at different mesh densities.
masterStl = 'Femur_Bottom_finalfinal.stl';   % femur  (master / fixed)
slaveStl  = 'Tibia_Top_Final.STL';           % tibia  (slave  / refined) -- coarse, as in poster

% --- Session selection (4 trajectories per session, Static is 1st) ---
trajPerSession = 4;
staticPosition = 1;           % "Static" trajectory index within each session block
excludeRuns    = 1;           % <-- run 1 excluded; sessions 2..5 are used

% --- Contact / convergence settings (UNCHANGED from poster) ---
contactFcn        = @computeContactArea_STS_hybrid_1;
tol               = 1.5;
analyticalArea    = 2880;

maxLevels   = 30;     % allow more levels since each step is now gentler
convTolPct  = 5;      % convergence threshold (dashed line on the dA% graph)
convConsec  = 10;
minLevels   = 2;
expandRings = 1;

% --- Refinement granularity ---
% The poster split EVERY contact-zone triangle each level (1 -> 4), so the
% mean edge length ~halved per level and dA% jumped in big steps (e.g. 9% -> 4%).
% To get more intermediate points, we now midpoint-split only the largest-edge
% FRACTION of the contact zone each level. Smaller fraction = finer steps / more
% points. 1.0 reproduces the original aggressive behaviour.
refineFraction = 0.2;

% ============ POSTER FONT / LINE SETTINGS ============
posterFont.title    = 30;
posterFont.label    = 28;
posterFont.tick     = 24;
posterFont.legend   = 20;
posterFont.weight   = 'normal';
posterLine.width    = 3.5;
posterLine.refWidth = 2.0;
posterLine.marker   = 12;
% =====================================================

set(0, 'DefaultFigureWindowStyle', 'normal');

opts.viewAzEl          = [30 20];
opts.masterColor       = [0.55 0.70 0.85];
opts.slaveColor        = [0.85 0.70 0.55];
opts.contactColor      = [1.0  0.20 0.20];
opts.refinedEdge       = [0.10 0.30 0.10];
makeZoningFigures      = false;   % only the combined dA% graph is wanted; skip all per-level/per-session figures

outDir = projectRoot;

%% =============================== LOAD =================================
fprintf('\n=== Mesh convergence (POSTER, digitisation transform) tol=%.2f mm ===\n', tol);

% --- mat file ---
matPath = fullfile(projectRoot, matFile);
if exist(matPath,'file')~=2, matPath = matFile; end
assert(exist(matPath,'file')==2, 'Cannot find %s', matPath);
S = load(matPath);
fprintf('Loaded %s\n', matPath);

% (transform objects may need their class on the path, as in the digit script)
try
    addpath(genpath(fullfile(projectRoot, 'external', 'OpticalTracking', 'lib')));
    addpath(genpath(fullfile(projectRoot, 'external', 'OpticalTracking', 'external')));
catch
end

assert(isfield(S,'kinematics'), 'error.mat has no "kinematics" field.');
K        = S.kinematics;
trajList = K.trajectories;
nTraj    = numel(trajList);

if isfield(S,'digitisation')
    nRuns = numel(S.digitisation);
else
    nRuns = floor(nTraj / trajPerSession);
end
fprintf('Found %d trajectories, %d sessions.\n', nTraj, nRuns);

% Which sessions to run (run 1 excluded)
sessionsToRun = setdiff(1:nRuns, excludeRuns);
fprintf('Running sessions: %s  (excluded: %s)\n', ...
    mat2str(sessionsToRun), mat2str(excludeRuns));

% --- STLs ---
masterPath = resolveStl(projectRoot, masterStl);
slavePath  = resolveStl(projectRoot, slaveStl);
m_mas = stlread(masterPath); F_mas0 = m_mas.ConnectivityList; V_mas0 = m_mas.Points;
m_slv = stlread(slavePath);  F_slv0 = m_slv.ConnectivityList; V_slv0 = m_slv.Points;
fprintf('Master loaded: %d verts, %d faces  (%s)\n', size(V_mas0,1), size(F_mas0,1), masterStl);
fprintf('Slave  loaded: %d verts, %d faces  (%s)\n', size(V_slv0,1), size(F_slv0,1), slaveStl);

% Homogeneous master/slave vertices (transformed fresh each session)
Vmas_h = [V_mas0, ones(size(V_mas0,1),1)].';
Vslv_h = [V_slv0, ones(size(V_slv0,1),1)].';

%% =================== PER-SESSION CONVERGENCE ==========================
cfg = struct('maxLevels',maxLevels, 'convTolPct',convTolPct, ...
             'convConsec',convConsec, 'minLevels',minLevels, ...
             'expandRings',expandRings, 'analyticalArea',analyticalArea, ...
             'refineFraction',refineFraction, 'makeZoning',makeZoningFigures);

sessionResults = struct([]);
sessCols = lines(max(numel(sessionsToRun),1)) * 0.85;

for si = 1:numel(sessionsToRun)
    r   = sessionsToRun(si);
    idx = staticPosition + trajPerSession * (r - 1);
    fprintf('\n----------------------------------------------------------\n');
    fprintf('SESSION %d  (Static trajectory index %d)\n', r, idx);

    % --- check Static naming (soft) ---
    name = '';
    try, name = char(trajList(idx).LoadingCondition); catch, end
    if ~isempty(name) && ~strcmpi(name,'Static')
        warning('Trajectory %d is "%s", expected "Static". Continuing anyway.', idx, name);
    end

    % --- pull frame-1 composed transforms (the digitisation transform) ---
    Tf = []; Tt = [];
    try, Tf = trajList(idx).Transform.gTfi(:,:,1); catch, end
    try, Tt = trajList(idx).Transform.gTti(:,:,1); catch, end
    if isempty(Tf) || isempty(Tt) || any(~isfinite([Tf(:);Tt(:)]))
        warning('Session %d: missing/invalid transforms, skipping.', r);
        continue;
    end

    % --- apply transforms (REPLACES the manual rotation + XY/Z + Z-sweep) ---
    V_mas = (Tf * Vmas_h).'; V_mas = V_mas(:,1:3);
    V_slv = (Tt * Vslv_h).'; V_slv = V_slv(:,1:3);

    suffix = sprintf('_digit_session%02d', r);

    % --- run the convergence machinery on this session ---
    out = runSessionConvergence(F_mas0, V_mas, F_slv0, V_slv, ...
        contactFcn, tol, cfg, opts, posterFont, posterLine, outDir, suffix);
    out.session = r;
    out.staticIdx = idx;

    if isempty(sessionResults)
        sessionResults = out;
    else
        sessionResults(end+1) = out; %#ok<SAGROW>
    end
end

assert(~isempty(sessionResults), 'No sessions produced a convergence result.');

%% =================== COMBINED dA% GRAPH (the only output) =============
fprintf('\n==================== COMBINED dA%% GRAPH (%d sessions) ====================\n', ...
    numel(sessionResults));

fig = figure('Color','w','Position',[80 80 1200 720], 'Name','dA% convergence (all sessions)');
hold on; grid on; box on;
legEntries = strings(numel(sessionResults),1);
for si = 1:numel(sessionResults)
    o = sessionResults(si);
    plot(o.meanEdge, o.dA, '-o', 'LineWidth', posterLine.width, ...
        'MarkerSize', posterLine.marker, 'MarkerFaceColor', sessCols(si,:), ...
        'Color', sessCols(si,:));
    legEntries(si) = sprintf('session %d', o.session);
end
yline(convTolPct, 'k--', 'LineWidth', posterLine.refWidth);
legEntries(end+1) = sprintf('%g%% convergence', convTolPct);
set(gca, 'XDir','reverse', 'XScale','log', 'FontSize', posterFont.tick, 'LineWidth',1.4);
xlabel('Mean edge length of contact triangles (mm)', ...
    'FontSize', posterFont.label, 'FontWeight', posterFont.weight);
ylabel('|\DeltaA| % vs previous level', ...
    'FontSize', posterFont.label, 'FontWeight', posterFont.weight);
legend(legEntries, 'Location','northeast', 'FontSize', posterFont.legend);
exportgraphics(fig, fullfile(outDir, 'meshconvergence_digit_dApct_all_sessions.png'), 'Resolution', 200);

% --- underlying data (one tidy CSV) ---
dataT = table();
for si = 1:numel(sessionResults)
    o = sessionResults(si);
    L = numel(o.dA);
    dataT = [dataT; table(repmat(o.session,L,1), (1:L)', o.meanEdge(:), ...
        o.A_red(:), o.dA(:), ...
        'VariableNames', {'session','level','mean_edge_contact_mm','A_red_mm2','dA_pct_vs_prev'})]; %#ok<AGROW>
end
writetable(dataT, fullfile(outDir, 'meshconvergence_digit_dApct_all_sessions.csv'));

fprintf('Done. Wrote meshconvergence_digit_dApct_all_sessions.png (+ .csv).\n');


%% =========================================================================
%% HELPERS
%% =========================================================================
function p = resolveStl(root, name)
    p = fullfile(root, 'model', name);
    if exist(p,'file')~=2, p = fullfile(root, name); end
    assert(exist(p,'file')==2, 'STL not found: %s', name);
end

function out = runSessionConvergence(F_mas, V_mas, F_slv0, V_slv0, ...
        contactFcn, tol, cfg, opts, posterFont, posterLine, outDir, suffix)
% Runs the identical iterative mesh-convergence algorithm from the poster
% script on a single session. Master fixed, slave (tibia) refined.

    masterBody = buildBodyStruct(F_mas, V_mas);

    F_slv = F_slv0; V_slv = V_slv0;

    maxL = cfg.maxLevels;
    A_red     = nan(1,maxL);  A_alg   = nan(1,maxL);
    Nf        = nan(1,maxL);  dA      = nan(1,maxL);
    meanEdge  = nan(1,maxL);  meanEdgeAll = nan(1,maxL);
    nMask     = nan(1,maxL);

    belowCount = 0; A_prev = NaN; levelsRun = 0; converged = false;

    for k = 1:maxL
        levelsRun = k;
        slaveBody = buildBodyStruct(F_slv, V_slv);
        try
            res = contactFcn(masterBody, slaveBody, tol);
        catch
            try
                res = contactFcn(masterBody, slaveBody, struct('tol', tol));
            catch ME
                warning('Contact failed at level %d: %s', k, ME.message); break;
            end
        end

        A_alg(k)    = res.contactArea;
        contactMask = res.contactMask;
        if isempty(contactMask) || numel(contactMask) ~= size(F_slv,1)
            contactMask = false(size(F_slv,1),1);
        end
        contactMask = logical(contactMask(:));

        faceAreas = triFaceAreas(F_slv, V_slv);
        A_red(k)  = sum(faceAreas(contactMask));
        Nf(k)     = size(F_slv,1);
        nMask(k)  = nnz(contactMask);

        if any(contactMask)
            meanEdge(k) = meanEdgeLength(F_slv(contactMask,:), V_slv);
        end
        meanEdgeAll(k) = meanEdgeLength(F_slv, V_slv);

        if ~isnan(A_prev) && A_prev > 1e-9
            dA(k) = 100 * abs(A_red(k) - A_prev) / A_prev;
        end
        A_prev = A_red(k);

        fprintf('  Level %2d: faces=%6d  contact=%5d  mean-edge=%.3f  A_red=%8.2f  A_alg=%8.2f  dA%%=%.2f\n', ...
            k, Nf(k), nMask(k), meanEdge(k), A_red(k), A_alg(k), dA(k));

        if cfg.makeZoning
            plotZoningPoster(F_slv, V_slv, contactMask, F_mas, V_mas, k, ...
                A_red(k), tol, opts, posterFont, posterLine, ...
                fullfile(outDir, sprintf('meshconvergence%s_zoning_level%02d.png', suffix, k)));
        end

        if k >= cfg.minLevels && ~isnan(dA(k)) && dA(k) < cfg.convTolPct
            belowCount = belowCount + 1;
        else
            belowCount = 0;
        end
        if belowCount >= cfg.convConsec
            fprintf('  Converged: |dA%%| < %.1f%% for %d consecutive levels.\n', cfg.convTolPct, cfg.convConsec);
            converged = true; break;
        end
        if k == maxL
            fprintf('  Reached maxLevels (%d).\n', maxL); break;
        end

        % --- gentler refinement: midpoint-split only the largest-edge
        %     FRACTION of the contact zone, so the mean edge length (and dA%)
        %     steps down gradually instead of halving each level ---
        refineZone = contactMask;
        for rr = 1:cfg.expandRings
            refineZone = expandOneRing(F_slv, refineZone);
        end
        zoneIdx = find(refineZone);
        if isempty(zoneIdx)
            fprintf('  No triangles in refinement zone; stopping.\n'); break;
        end
        edgeMax = maxEdgePerFace(F_slv(zoneIdx,:), V_slv);   % longest edge per zone face
        [~, ord] = sort(edgeMax, 'descend');
        nPick = max(1, ceil(cfg.refineFraction * numel(zoneIdx)));
        refineMask = false(size(F_slv,1),1);
        refineMask(zoneIdx(ord(1:nPick))) = true;
        [F_slv, V_slv] = refineMarkedMidpoint(F_slv, V_slv, refineMask);
    end

    out.A_red       = A_red(1:levelsRun);
    out.A_alg       = A_alg(1:levelsRun);
    out.Nf          = Nf(1:levelsRun);
    out.dA          = dA(1:levelsRun);
    out.meanEdge    = meanEdge(1:levelsRun);
    out.meanEdgeAll = meanEdgeAll(1:levelsRun);
    out.nMask       = nMask(1:levelsRun);
    out.levelsRun   = levelsRun;
    out.converged   = converged;
end

function A = triFaceAreas(F, V)
    p1 = V(F(:,1),:); p2 = V(F(:,2),:); p3 = V(F(:,3),:);
    A = 0.5 * vecnorm(cross(p2 - p1, p3 - p1, 2), 2, 2);
end

function e = maxEdgePerFace(F, V)
    if isempty(F), e = []; return; end
    e1 = vecnorm(V(F(:,2),:) - V(F(:,1),:), 2, 2);
    e2 = vecnorm(V(F(:,3),:) - V(F(:,2),:), 2, 2);
    e3 = vecnorm(V(F(:,1),:) - V(F(:,3),:), 2, 2);
    e = max([e1 e2 e3], [], 2);
end

function L = meanEdgeLength(F, V)
    if isempty(F), L = NaN; return; end
    e1 = vecnorm(V(F(:,2),:) - V(F(:,1),:), 2, 2);
    e2 = vecnorm(V(F(:,3),:) - V(F(:,2),:), 2, 2);
    e3 = vecnorm(V(F(:,1),:) - V(F(:,3),:), 2, 2);
    L = mean([e1; e2; e3]);
end

function mask_out = expandOneRing(F, mask_in)
    if ~any(mask_in), mask_out = mask_in; return; end
    vertsInMask = unique(F(mask_in,:));
    isVertInMask = false(max(F(:)),1);
    isVertInMask(vertsInMask) = true;
    touchesMaskVert = any(isVertInMask(F),2);
    mask_out = mask_in | touchesMaskVert;
end

function [F2, V2] = refineMarkedMidpoint(F, V, mask)
    if ~any(mask), F2 = F; V2 = V; return; end
    V2 = V;
    edgeMap = containers.Map('KeyType','char','ValueType','int32');
    F_keep      = F(~mask,:);
    F_to_refine = F(mask,:);
    Fnew = zeros(4*size(F_to_refine,1),3);
    o = 0;
    for i = 1:size(F_to_refine,1)
        a = F_to_refine(i,1); b = F_to_refine(i,2); c = F_to_refine(i,3);
        m_ab = midVert(a,b); m_bc = midVert(b,c); m_ca = midVert(c,a);
        o = o+1; Fnew(o,:) = [a,    m_ab, m_ca];
        o = o+1; Fnew(o,:) = [m_ab, b,    m_bc];
        o = o+1; Fnew(o,:) = [m_ca, m_bc, c   ];
        o = o+1; Fnew(o,:) = [m_ab, m_bc, m_ca];
    end
    F2 = [F_keep; Fnew(1:o,:)];

    function idx = midVert(i1, i2)
        key = sprintf('%d_%d', min(i1,i2), max(i1,i2));
        if isKey(edgeMap, key), idx = edgeMap(key);
        else
            V2(end+1,:) = 0.5 * (V2(i1,:) + V2(i2,:));
            idx = size(V2,1);
            edgeMap(key) = int32(idx);
        end
    end
end

function plotZoningPoster(F_slv, V_slv, contactMask, F_mas, V_mas, level, A, tol, ...
                          opts, posterFont, posterLine, outPng)
    vis = 'off'; if isfield(opts,'showZoningFigures') && opts.showZoningFigures, vis = 'on'; end
    fig = figure('Color','w','Position',[60 60 1300 850], ...
        'Name', sprintf('Level %d', level), 'Visible', vis);
    hold on; grid on; axis equal; view(opts.viewAzEl);
    xlabel('X (mm)','FontSize',posterFont.label,'FontWeight',posterFont.weight);
    ylabel('Y (mm)','FontSize',posterFont.label,'FontWeight',posterFont.weight);
    zlabel('Z (mm)','FontSize',posterFont.label,'FontWeight',posterFont.weight);
    set(gca,'FontSize',posterFont.tick,'LineWidth',1.4);
    patch('Faces',F_mas,'Vertices',V_mas, ...
        'FaceColor',opts.masterColor,'EdgeColor','none','FaceAlpha',0.30);
    patch('Faces',F_slv,'Vertices',V_slv, ...
        'FaceColor',opts.slaveColor,'EdgeColor',opts.refinedEdge, ...
        'FaceAlpha',0.55,'LineWidth',0.3);
    if any(contactMask)
        patch('Faces',F_slv(contactMask,:),'Vertices',V_slv, ...
            'FaceColor',opts.contactColor,'EdgeColor','k', ...
            'FaceAlpha',0.90,'LineWidth',0.4);
    end
    camlight; lighting gouraud;
    exportgraphics(fig, outPng, 'Resolution', 180);
    if strcmp(vis,'off'), close(fig); end
end