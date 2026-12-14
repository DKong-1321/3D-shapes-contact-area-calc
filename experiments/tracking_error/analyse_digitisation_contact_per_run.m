% analyse_digitisation_error.m
% -------------------------------------------------------------------------
% For each digitisation run in the .mat, generate one figure showing the
% two STLs in their static neutral pose with the contact patch highlighted.
% Saves one PNG per run + a CSV summary of contact areas across runs.
%
% Auto-detects the multi-run storage:
%   * digitisation as 1xN array          -> per-element digitisation(i).transforms
%   * 4x4xN stacked transforms           -> single digitisation,
%                                            transforms.tibia.transform 4x4xN
%   * single run only                    -> still runs, just produces one figure
%
% If your storage doesn't match either layout the script will fail with a
% clear error describing what it found.
% -------------------------------------------------------------------------

clear; clc; close all;

%% =========================== USER SETTINGS ============================
primaryFile  = 'error.mat';     % the .mat with N runs
projectRoot  = project_root();

femurStlPath = 'Femur_Bottom_finalfinal.stl';
tibiaStlPath = 'Tibia_Top_finalfinal.stl';

contactFcn    = @computeContactArea_STS_hybrid;
contactTol_mm = 0.50;

opts.viewAzEl     = [30 20];
opts.faceAlpha    = 0.85;
opts.topColor     = [0.85 0.70 0.55];
opts.botColor     = [0.55 0.70 0.85];
opts.contactColor = [0.90 0.20 0.20];
opts.savePngPerRun = true;

%% =============================== LOAD =================================
fprintf('\n=== analyse_digitisation_error ===\n');
assert(exist(primaryFile,'file')==2, 'Cannot find %s', primaryFile);
S = load(primaryFile);
fprintf('Loaded %s\n', primaryFile);

try
    addpath(genpath(fullfile(projectRoot, 'external', 'OpticalTracking', 'lib')));
    addpath(genpath(fullfile(projectRoot, 'external', 'OpticalTracking', 'external')));
catch
end

assert(exist(func2str(contactFcn),'file')==2, ...
    'Contact function "%s" not on path.', func2str(contactFcn));
assert(exist('buildBodyStruct','file')==2, 'buildBodyStruct not on path.');

%% =================== STL LOADING ======================================
[F_top, V_top] = tryLoadStl(femurStlPath);
[F_bot, V_bot] = tryLoadStl(tibiaStlPath);
assert(~isempty(F_top), 'Cannot load top STL: %s', femurStlPath);
assert(~isempty(F_bot), 'Cannot load bottom STL: %s', tibiaStlPath);
fprintf('Loaded STLs:\n');
fprintf('  Top    : %d verts / %d faces\n', size(V_top,1), size(F_top,1));
fprintf('  Bottom : %d verts / %d faces\n', size(V_bot,1), size(F_bot,1));

%% =================== AUTO-DETECT RUN LAYOUT ===========================
[runs_gTfi, runs_gTti, nRuns, layout] = discoverRuns(S);
fprintf('Detected %d digitisation run(s) (layout: %s)\n', nRuns, layout);

%% =================== PROCESS EACH RUN =================================
A_per_run = nan(nRuns, 1);
nFaces    = nan(nRuns, 1);

for r = 1:nRuns
    gTf = runs_gTfi(:,:,r);
    gTt = runs_gTti(:,:,r);

    V_top_g = applyRigid(gTf, V_top);
    V_bot_g = applyRigid(gTt, V_bot);

    master = buildBodyStruct(F_top, V_top_g);
    slave  = buildBodyStruct(F_bot, V_bot_g);

    res = [];
    try, res = contactFcn(master, slave, contactTol_mm);
    catch ME1
        try, res = contactFcn(master, slave, struct('tol', contactTol_mm));
        catch ME2, error('Contact failed run %d: %s / %s', r, ME1.message, ME2.message);
        end
    end

    A_r  = pickField(res, {'contactArea','area','A_total','A','contact_area'});
    mask = pickField(res, {'contactMask','mask','contact_mask','inContact','slaveMask','maskSlave'});

    A_per_run(r) = A_r;
    nFaces(r)    = size(F_bot,1);

    fprintf('  Run %2d : A = %.3f mm^2\n', r, A_r);

    % ---- One figure per run ----
    fig = figure('Color','w','Name',sprintf('Digitisation run %d', r), ...
        'Position',[60 60 800 700]);
    hold on; grid on; axis equal; view(opts.viewAzEl);
    xlabel('X (mm)'); ylabel('Y (mm)'); zlabel('Z (mm)');

    patch('Faces', F_top, 'Vertices', V_top_g, ...
        'FaceColor', opts.topColor, 'EdgeColor','none','FaceAlpha',opts.faceAlpha);
    patch('Faces', F_bot, 'Vertices', V_bot_g, ...
        'FaceColor', opts.botColor, 'EdgeColor','none','FaceAlpha',opts.faceAlpha);

    if islogical(mask) && numel(mask) == size(F_bot,1)
        patch('Faces', F_bot(mask,:), 'Vertices', V_bot_g, ...
            'FaceColor', opts.contactColor, 'EdgeColor','none','FaceAlpha',1.0);
    elseif isnumeric(mask) && ~all(isnan(mask(:))) && numel(mask) == size(F_bot,1)
        patch('Faces', F_bot(logical(mask),:), 'Vertices', V_bot_g, ...
            'FaceColor', opts.contactColor, 'EdgeColor','none','FaceAlpha',1.0);
    end

    camlight; lighting gouraud;
    title(sprintf('Digitisation run %d   |   tol = %.3f mm   |   A = %.2f mm^2', ...
        r, contactTol_mm, A_r));

    if opts.savePngPerRun
        pngPath = fullfile(projectRoot, sprintf('digitisation_run_%02d.png', r));
        exportgraphics(fig, pngPath, 'Resolution', 200);
    end
end

%% =================== SUMMARY ACROSS RUNS ==============================
A_mean = mean(A_per_run,'omitnan');
A_std  = std(A_per_run,0,'omitnan');
A_rms  = sqrt(mean((A_per_run - A_mean).^2,'omitnan'));
A_min  = min(A_per_run); A_max = max(A_per_run);

fprintf('\nContact area across %d digitisation runs (tol = %.3f mm):\n', nRuns, contactTol_mm);
fprintf('  mean = %.3f mm^2   std = %.3f mm^2   RMS dev = %.3f mm^2\n', A_mean, A_std, A_rms);
fprintf('  range [min max] = [%.3f  %.3f]   max-min = %.3f mm^2\n', A_min, A_max, A_max - A_min);
fprintf('  rel std = %.2f %%\n', 100 * A_std / A_mean);

% --- Summary bar chart of A per run
figS = figure('Color','w','Name','Contact area per digitisation run','Position',[60 60 800 500]);
bar(1:nRuns, A_per_run, 'FaceColor',[0.30 0.50 0.80]); hold on; grid on;
yline(A_mean,'--k','LineWidth',1.2,'DisplayName',sprintf('mean = %.2f mm^2', A_mean));
xlabel('Digitisation run'); ylabel('Contact area (mm^2)');
title(sprintf('Contact area per digitisation run  (mean %.2f, std %.3f mm^2)', A_mean, A_std));
legend('Location','best');
exportgraphics(figS, fullfile(projectRoot, 'digitisation_area_per_run.png'), 'Resolution', 200);

% --- CSV
csvPath = fullfile(projectRoot, 'digitisation_contact_area_per_run.csv');
Tcsv = table((1:nRuns)', A_per_run, 'VariableNames', {'run','contactArea_mm2'});
writetable(Tcsv, csvPath);
fprintf('  Saved CSV: %s\n', csvPath);

fprintf('\nDone.\n');

%% =======================================================================
%% =========================== HELPERS ===================================
%% =======================================================================
function [gTfi_all, gTti_all, nRuns, layout] = discoverRuns(S)
% Tries to find N runs of digitisation transforms in S.
% Returns 4x4xN stacks for femur (gTfi) and tibia (gTti) transforms.

D = [];
if isfield(S,'digitisation'), D = S.digitisation; end

% --- Case A: digitisation is an array
if ~isempty(D) && numel(D) > 1
    nRuns = numel(D);
    gTfi_all = nan(4,4,nRuns);
    gTti_all = nan(4,4,nRuns);
    for i = 1:nRuns
        gTfi_all(:,:,i) = D(i).transforms.femur.transform;
        gTti_all(:,:,i) = D(i).transforms.tibia.transform;
    end
    layout = 'digitisation array';
    return;
end

% --- Case B: single digitisation, transforms stacked 4x4xN
if ~isempty(D) && isfield(D,'transforms')
    Tf = D.transforms.femur.transform;
    Tt = D.transforms.tibia.transform;
    if ndims(Tf) == 3 && size(Tf,3) > 1 && size(Tt,3) == size(Tf,3)
        nRuns = size(Tf,3);
        gTfi_all = Tf; gTti_all = Tt;
        layout = 'stacked 4x4xN transforms';
        return;
    end
    if isequal(size(Tf),[4 4]) && isequal(size(Tt),[4 4])
        nRuns = 1;
        gTfi_all = Tf; gTti_all = Tt;
        layout = 'single run (only one set of transforms in file)';
        return;
    end
end

% --- Nothing matched
fprintf('discoverRuns: could not detect multi-run layout. What I see:\n');
if isempty(D)
    fprintf('  no `digitisation` field in the .mat\n');
else
    fprintf('  numel(digitisation) = %d\n', numel(D));
    if isfield(D,'transforms')
        try, fprintf('  size(femur.transform) = %s\n', mat2str(size(D.transforms.femur.transform))); catch, end
        try, fprintf('  size(tibia.transform) = %s\n', mat2str(size(D.transforms.tibia.transform))); catch, end
    end
end
error(['discoverRuns: storage layout not recognised. Expected one of:\n' ...
       '  (a) digitisation as a 1xN array\n' ...
       '  (b) digitisation.transforms.{tibia,femur}.transform of size 4x4xN\n' ...
       'Tell me which layout you actually have and I''ll patch this.']);
end

% -------------------------------------------------------------------------
function [F, V] = tryLoadStl(p)
F = []; V = [];
if isempty(p) || exist(p,'file') ~= 2, return; end
try
    m = stlread(p);
    F = m.ConnectivityList;
    V = m.Points;
catch
end
end

% -------------------------------------------------------------------------
function Vout = applyRigid(T, V)
Vh = [V ones(size(V,1),1)];
Vt = (T * Vh.').';
Vout = Vt(:,1:3);
end

% -------------------------------------------------------------------------
function v = pickField(s, candidates)
v = nan;
for i = 1:numel(candidates)
    if isfield(s, candidates{i})
        v = s.(candidates{i}); return;
    end
end
end