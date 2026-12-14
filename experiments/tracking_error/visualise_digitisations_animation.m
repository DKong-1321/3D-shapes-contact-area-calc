% visualise_digitisations_animation.m
% -------------------------------------------------------------------------
% For each of the 4 motion conditions (Static, forward_backwards,
% side_to_side, up_down), render an MP4 showing how the femur+tibia STLs
% move under each of the 5 digitisation sessions in 5 side-by-side panels.
%
% Lets you visually compare how digitisation variability affects the
% bones' motion through the same nominally-identical recorded motion.
%
% Setup:
%   - error.mat contains 20 trajectories = 5 sessions x 4 conditions in
%     interleaved order: session r's conditions sit at trajectory
%     indices 1+(r-1)*4 .. 4+(r-1)*4 (Static, fwd/bwd, side, up/dn).
%   - For each condition, the 5 trajectories from sessions 1..5 are
%     rendered together.
%   - Frame stride 10 (every 10th frame is animated).
%   - No contact patch.
%   - MP4 output per condition.
% -------------------------------------------------------------------------

clear; clc; close all;

%% =========================== USER SETTINGS ============================
primaryFile  = 'error.mat';
projectRoot  = project_root();

femurStlPath = 'Femur_Bottom_finalfinal.stl';
tibiaStlPath = 'Tibia_Top_finalfinal.stl';

% Conditions in the order they appear within each session block
conditionsInSession = {'Static', 'forward_backwards', 'side_to_side', 'up_down'};
trajPerSession      = numel(conditionsInSession);

% Animation settings
frameStride  = 1;       % every Nth frame
fps          = 10;       % MP4 frame rate
mp4Quality   = 90;       % VideoWriter quality 0-100

% Visual styling
opts.femurColor = [0.85 0.70 0.55];
opts.tibiaColor = [0.55 0.70 0.85];
opts.faceAlpha  = 0.85;
opts.edgeColor  = 'none';
opts.viewAzEl   = [30 20];

% Transform validity check
optsVal.transformMaxTrans   = 5e3;
optsVal.rotOrthogonalityTol = 0.05;

%% =============================== LOAD =================================
fprintf('\n=== visualise_digitisations_animation ===\n');
assert(exist(primaryFile,'file')==2, 'Cannot find %s', primaryFile);
S = load(primaryFile);
K = S.kinematics;
trajList = K.trajectories;
nTraj = numel(trajList);
fprintf('Loaded %s, %d trajectories\n', primaryFile, nTraj);

nSessions = nTraj / trajPerSession;
assert(mod(nTraj, trajPerSession) == 0, ...
    'Trajectory count %d not divisible by trajPerSession=%d', nTraj, trajPerSession);
fprintf('Inferred %d sessions x %d conditions = %d trajectories\n', ...
    nSessions, trajPerSession, nTraj);

m_fem = stlread(femurStlPath); F_fem = m_fem.ConnectivityList; V_fem = m_fem.Points;
m_tib = stlread(tibiaStlPath); F_tib = m_tib.ConnectivityList; V_tib = m_tib.Points;
fprintf('Femur STL: %d verts, %d faces\n', size(V_fem,1), size(F_fem,1));
fprintf('Tibia STL: %d verts, %d faces\n', size(V_tib,1), size(F_tib,1));

V_fem_h = [V_fem, ones(size(V_fem,1),1)].';
V_tib_h = [V_tib, ones(size(V_tib,1),1)].';

%% =================== SANITY CHECK CONDITION ORDER =====================
% Verify trajectory naming matches expected condition pattern
for r = 1:nSessions
    for c = 1:trajPerSession
        idx = (r-1)*trajPerSession + c;
        try
            name = char(trajList(idx).LoadingCondition);
            expected = conditionsInSession{c};
            if ~strcmpi(name, expected)
                warning('Session %d, condition slot %d: expected "%s" but got "%s" at traj %d', ...
                    r, c, expected, name, idx);
            end
        catch
            warning('Could not read LoadingCondition for trajectory %d', idx);
        end
    end
end

%% =================== ANIMATE EACH CONDITION ===========================
for cIdx = 1:trajPerSession
    cond = conditionsInSession{cIdx};
    fprintf('\n=== Condition: %s ===\n', cond);

    % Collect this condition's trajectory for each session
    trajIdxPerSession = nan(nSessions, 1);
    nFramesPerSession = zeros(nSessions, 1);
    for r = 1:nSessions
        trajIdxPerSession(r) = (r-1)*trajPerSession + cIdx;
        nFramesPerSession(r) = size(trajList(trajIdxPerSession(r)).Transform.gTfi, 3);
    end
    nFramesCommon = min(nFramesPerSession);
    fprintf('  Sessions have %s frames; using %d common\n', ...
        mat2str(nFramesPerSession(:)'), nFramesCommon);

    % Frame indices to render
    frameSet = 1:frameStride:nFramesCommon;
    nRender = numel(frameSet);
    fprintf('  Rendering %d frames (stride %d, fps %d)\n', nRender, frameStride, fps);

    % Compute global axis limits by sweeping a coarse subset of frames
    % across all sessions, so the camera frame stays consistent.
    [xLim, yLim, zLim] = computeGlobalAxisLimits(trajList, trajIdxPerSession, ...
        V_fem_h, V_tib_h, frameSet, optsVal);

    % Set up figure
    fig = figure('Color','w','Position',[60 60 1800 500], 'Visible','off');
    sgtitle(sprintf('Motion condition: %s   |   5 digitisation sessions side-by-side', cond), ...
        'Interpreter','none', 'FontSize', 12);

    axHandles    = gobjects(nSessions, 1);
    femurPatches = gobjects(nSessions, 1);
    tibiaPatches = gobjects(nSessions, 1);

    for r = 1:nSessions
        axHandles(r) = subplot(1, nSessions, r);
        hold(axHandles(r), 'on');
        axis(axHandles(r), 'equal'); grid(axHandles(r), 'on');
        view(axHandles(r), opts.viewAzEl);
        xlim(axHandles(r), xLim); ylim(axHandles(r), yLim); zlim(axHandles(r), zLim);
        xlabel(axHandles(r),'X (mm)'); ylabel(axHandles(r),'Y (mm)'); zlabel(axHandles(r),'Z (mm)');
        title(axHandles(r), sprintf('Session %d', r));

        % Empty patches that we'll update each frame
        femurPatches(r) = patch(axHandles(r), 'Faces', F_fem, 'Vertices', V_fem, ...
            'FaceColor', opts.femurColor, 'EdgeColor', opts.edgeColor, ...
            'FaceAlpha', opts.faceAlpha);
        tibiaPatches(r) = patch(axHandles(r), 'Faces', F_tib, 'Vertices', V_tib, ...
            'FaceColor', opts.tibiaColor, 'EdgeColor', opts.edgeColor, ...
            'FaceAlpha', opts.faceAlpha);
        camlight(axHandles(r)); lighting(axHandles(r), 'gouraud');
    end

    % Set up VideoWriter
    mp4File = fullfile(projectRoot, sprintf('digitisation_animation_%s.mp4', cond));
    vw = VideoWriter(mp4File, 'MPEG-4');
    vw.FrameRate = fps;
    vw.Quality   = mp4Quality;
    open(vw);

    set(fig, 'Visible', 'on');     % required for getframe to work properly
    drawnow;

    tStart = tic;
    for fi = 1:nRender
        f = frameSet(fi);

        for r = 1:nSessions
            gTfi = trajList(trajIdxPerSession(r)).Transform.gTfi;
            gTti = trajList(trajIdxPerSession(r)).Transform.gTti;

            if f > size(gTfi, 3) || f > size(gTti, 3)
                continue;
            end

            T_fem = gTfi(:,:,f);
            T_tib = gTti(:,:,f);

            if ~isValidTransform(T_fem, optsVal) || ~isValidTransform(T_tib, optsVal)
                continue;
            end

            Vf_w = (T_fem * V_fem_h).'; Vf_w = Vf_w(:,1:3);
            Vt_w = (T_tib * V_tib_h).'; Vt_w = Vt_w(:,1:3);

            set(femurPatches(r), 'Vertices', Vf_w);
            set(tibiaPatches(r), 'Vertices', Vt_w);
            title(axHandles(r), sprintf('Session %d   |   frame %d / %d', r, f, nFramesCommon));
        end

        drawnow;
        writeVideo(vw, getframe(fig));

        if mod(fi, max(1, round(nRender/10))) == 0
            fprintf('  ...frame %d / %d  (%.1fs)\n', fi, nRender, toc(tStart));
        end
    end

    close(vw);
    set(fig, 'Visible', 'off');
    close(fig);
    fprintf('  Wrote: %s  (%.1fs total)\n', mp4File, toc(tStart));
end

fprintf('\nDone.\n');


%% =========================================================================
%% HELPERS
%% =========================================================================
function [xLim, yLim, zLim] = computeGlobalAxisLimits(trajList, trajIdxs, ...
                                                     V_fem_h, V_tib_h, frameSet, optsVal)
% Sweep all sessions and a coarse subset of frames to find an axis box
% that contains every pose. Avoids the bones jumping off-screen.

    sampleStep = max(1, floor(numel(frameSet) / 8));    % ~8 sample frames
    sampleFrames = frameSet(1:sampleStep:end);

    minPt = [ Inf  Inf  Inf];
    maxPt = [-Inf -Inf -Inf];

    for r = 1:numel(trajIdxs)
        gTfi = trajList(trajIdxs(r)).Transform.gTfi;
        gTti = trajList(trajIdxs(r)).Transform.gTti;
        for f = sampleFrames
            if f > size(gTfi,3) || f > size(gTti,3), continue; end
            T_fem = gTfi(:,:,f); T_tib = gTti(:,:,f);
            if ~isValidTransform(T_fem, optsVal) || ~isValidTransform(T_tib, optsVal)
                continue;
            end
            Vf = (T_fem * V_fem_h).'; Vf = Vf(:,1:3);
            Vt = (T_tib * V_tib_h).'; Vt = Vt(:,1:3);
            allV = [Vf; Vt];
            minPt = min(minPt, min(allV, [], 1));
            maxPt = max(maxPt, max(allV, [], 1));
        end
    end

    if any(~isfinite(minPt)) || any(~isfinite(maxPt))
        warning('Could not compute axis limits; using defaults.');
        xLim = [-100 100]; yLim = [-100 100]; zLim = [-100 100];
        return;
    end

    % Add 10% padding
    range = maxPt - minPt;
    pad = max(range * 0.10, 5);
    xLim = [minPt(1)-pad(1), maxPt(1)+pad(1)];
    yLim = [minPt(2)-pad(2), maxPt(2)+pad(2)];
    zLim = [minPt(3)-pad(3), maxPt(3)+pad(3)];
end

function tf = isValidTransform(T, opts)
    tf = false;
    if ~isequal(size(T), [4 4]), return; end
    if any(~isfinite(T(:))), return; end
    if any(abs(T(1:3,4)) > opts.transformMaxTrans), return; end
    R = T(1:3,1:3);
    if norm(R'*R - eye(3), 'fro') > opts.rotOrthogonalityTol, return; end
    if abs(det(R) - 1) > opts.rotOrthogonalityTol, return; end
    tf = true;
end