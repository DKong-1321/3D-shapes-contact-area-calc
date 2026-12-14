% visualise_contact_per_trajectory.m
% -------------------------------------------------------------------------
% Investigates why analyse_tracking_error.m is reporting 18 trajectories
% and why different trajectories give wildly different contact areas.
%
% Does two things:
%   1. Lists every trajectory in kinematics.trajectories with its name,
%      frame count, and a hash of its first transform so we can see
%      whether some are duplicates of each other.
%   2. For each trajectory, picks 3 representative frames (start / middle
%      / end) and renders the two STLs in their world positions with the
%      contact patch highlighted. This lets you see visually whether the
%      STLs are touching properly for each recording.
%
% Output: one figure per trajectory with 3 panels (start/mid/end).
% Console: a table of trajectory metadata.
% -------------------------------------------------------------------------

clear; clc; close all;

%% =========================== USER SETTINGS ============================
primaryFile  = 'error.mat';
projectRoot  = project_root();

femurStlPath = 'Femur_Bottom_finalfinal.stl';
tibiaStlPath = 'Tibia_Top_finalfinal.stl';

contactFcn    = @computeContactArea_STS_hybrid;
contactTol_mm = 0.50;

opts.viewAzEl     = [30 20];
opts.topColor     = [0.85 0.70 0.55];
opts.botColor     = [0.55 0.70 0.85];
opts.contactColor = [0.90 0.20 0.20];

opts.transformMaxTrans = 5e3;
opts.rotOrthogonalityTol = 0.05;

%% =============================== LOAD =================================
fprintf('\n=== visualise_contact_per_trajectory ===\n');
assert(exist(primaryFile,'file')==2, 'Cannot find %s', primaryFile);
S = load(primaryFile);
K = S.kinematics;
fprintf('Loaded %s\n', primaryFile);

try
    addpath(genpath(fullfile(projectRoot, 'external', 'OpticalTracking', 'lib')));
    addpath(genpath(fullfile(projectRoot, 'external', 'OpticalTracking', 'external')));
catch
end

m_top = stlread(femurStlPath); F_top = m_top.ConnectivityList; V_top = m_top.Points;
m_bot = stlread(tibiaStlPath); F_bot = m_bot.ConnectivityList; V_bot = m_bot.Points;

trajList = K.trajectories;
nTraj = numel(trajList);

%% =================== TRAJECTORY INVENTORY =============================
fprintf('\n========================================================================\n');
fprintf(' TRAJECTORY INVENTORY (%d total)\n', nTraj);
fprintf('========================================================================\n');
fprintf('%4s  %-40s  %6s  %12s  %12s  %s\n', ...
    'idx','LoadingCondition','frames','first-T hash','specimen','state');
fprintf('%s\n', repmat('-',1,100));

for t = 1:nTraj
    tj = trajList(t);
    name = '';
    try, name = char(tj.LoadingCondition); catch, end

    spec = '';
    try, spec = char(tj.SpecimenName); catch, end

    state = '';
    try, state = char(tj.SpecimenState); catch, end

    gTfi = tj.Transform.gTfi;
    nF = size(gTfi,3);

    % Hash of the first transform so we can spot duplicates by eye
    h = sprintf('%.3f', sum(gTfi(:,:,1), 'all'));

    fprintf('%4d  %-40s  %6d  %12s  %12s  %s\n', ...
        t, truncateName(name,40), nF, h, truncateName(spec,12), state);
end
fprintf('%s\n', repmat('-',1,100));

% Look for duplicate trajectories (same name + same first-transform hash)
fprintf('\nLooking for duplicate or near-duplicate trajectories...\n');
seenHashes = strings(0,1);
seenNames  = strings(0,1);
for t = 1:nTraj
    tj = trajList(t);
    name = ''; try, name = char(tj.LoadingCondition); catch, end
    h = sprintf('%.3f', sum(tj.Transform.gTfi(:,:,1), 'all'));
    if any(seenHashes == h) && any(seenNames == name)
        fprintf('  Trajectory %d ("%s") is a duplicate of an earlier one\n', t, name);
    end
    seenHashes(end+1) = h; %#ok<SAGROW>
    seenNames(end+1)  = name; %#ok<SAGROW>
end

%% =================== PER-TRAJECTORY VISUALISATION =====================
% For each trajectory, render 3 representative frames (start/mid/end)
% with the contact patch highlighted, plus the closest-point gap printed.

fprintf('\n========================================================================\n');
fprintf(' PER-TRAJECTORY CONTACT VISUALISATION\n');
fprintf('========================================================================\n');

V_top_h = [V_top, ones(size(V_top,1),1)].';
V_bot_h = [V_bot, ones(size(V_bot,1),1)].';

for t = 1:nTraj
    tj = trajList(t);
    name = ''; try, name = char(tj.LoadingCondition); catch, end
    gTfi = tj.Transform.gTfi;
    gTti = tj.Transform.gTti;
    nF = size(gTfi,3);
    if nF < 3, fprintf('  Skipping %d (only %d frames)\n', t, nF); continue; end

    % Pick start / middle / end
    pickFrames = unique([1, round(nF/2), nF]);
    nPick = numel(pickFrames);

    fig = figure('Color','w','Position',[60 60 1500 500], ...
        'Name', sprintf('Traj %d: %s', t, name));
    sgtitle(sprintf('Trajectory %d: %s  (%d frames)', t, name, nF), ...
        'Interpreter','none');

    fprintf('\nTraj %d (%s):\n', t, name);

    for p = 1:nPick
        fr = pickFrames(p);
        T_top = gTfi(:,:,fr);
        T_bot = gTti(:,:,fr);

        validT = isValidTransform(T_top, opts);
        validB = isValidTransform(T_bot, opts);

        subplot(1, nPick, p);
        hold on; grid on; axis equal; view(opts.viewAzEl);
        xlabel('X (mm)'); ylabel('Y (mm)'); zlabel('Z (mm)');

        if ~validT || ~validB
            title(sprintf('Frame %d - TRACKER LOST', fr), 'Color','r');
            fprintf('  Frame %4d: tracker lost (top valid: %d, bot valid: %d)\n', ...
                fr, validT, validB);
            continue;
        end

        Vt = (T_top * V_top_h).'; Vt = Vt(:,1:3);
        Vb = (T_bot * V_bot_h).'; Vb = Vb(:,1:3);

        patch('Faces',F_top,'Vertices',Vt,'FaceColor',opts.topColor, ...
            'EdgeColor','none','FaceAlpha',0.65);
        patch('Faces',F_bot,'Vertices',Vb,'FaceColor',opts.botColor, ...
            'EdgeColor','none','FaceAlpha',0.65);

        % Compute contact + render the contact patch on the slave (bottom)
        A_k = NaN;
        contactDisplayed = false;
        try
            master = buildBodyStruct(F_top, Vt);
            slave  = buildBodyStruct(F_bot, Vb);
            try
                res = contactFcn(master, slave, contactTol_mm);
            catch
                res = contactFcn(master, slave, struct('tol', contactTol_mm));
            end
            A_k  = pickField(res, {'contactArea','area','A_total','A','contact_area'});
            mask = pickField(res, {'contactMask','mask','contact_mask','inContact','slaveMask'});
            if (islogical(mask) || isnumeric(mask)) && ~all(isnan(mask(:))) && numel(mask) == size(F_bot,1)
                patch('Faces', F_bot(logical(mask),:), 'Vertices', Vb, ...
                    'FaceColor', opts.contactColor, 'EdgeColor','none', 'FaceAlpha',1.0);
                contactDisplayed = true;
            end
        catch ME
            fprintf('  Frame %4d: contact function failed: %s\n', fr, ME.message);
        end

        % Closest-point distance for context
        sample = randperm(size(Vt,1), min(300, size(Vt,1)));
        kdb = KDTreeSearcher(Vb);
        [~, d] = knnsearch(kdb, Vt(sample,:));

        camlight; lighting gouraud;
        title({sprintf('Frame %d / %d', fr, nF), ...
               sprintf('A = %.1f mm^2,  gap min %.2f / med %.2f mm', ...
                       A_k, min(d), median(d))});

        fprintf('  Frame %4d: A = %8.2f mm^2   gap min %.2f / med %.2f mm   contact rendered: %d\n', ...
            fr, A_k, min(d), median(d), contactDisplayed);
    end

    drawnow;

    % Save the figure as a PNG
    safeName = matlab.lang.makeValidName(name);
    pngFile = fullfile(projectRoot, ...
        sprintf('contact_visualise_traj%02d_%s.png', t, safeName));
    exportgraphics(fig, pngFile, 'Resolution', 150);
    fprintf('  Saved: %s\n', pngFile);
end

fprintf('\nDone.\n');

%% =======================================================================
function s = truncateName(name, n)
if isempty(name), s = '(empty)'; return; end
if numel(name) <= n, s = name; return; end
s = [name(1:n-3) '...'];
end

function v = pickField(s, candidates)
v = nan;
for i = 1:numel(candidates)
    if isfield(s, candidates{i})
        v = s.(candidates{i}); return;
    end
end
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