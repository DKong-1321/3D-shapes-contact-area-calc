% animate_cylinders_applyKinematicsOffset_toMatrices.m
clear; clc; close all;

%% ===== PATHS =====
dataDir  = fullfile(project_root(),'data');
modelDir = fullfile(project_root(),'model','cylinder');

matPath  = fullfile(dataDir,'cylinders.mat');
femurSTL = fullfile(modelDir,'correct_top.STL');        % femur (top / knob)
tibiaSTL = fullfile(modelDir,'correct_bottom 1.STL');   % tibia (bottom / hole)

assert(exist(matPath,'file')==2,  'Missing: %s', matPath);
assert(exist(femurSTL,'file')==2, 'Missing: %s', femurSTL);
assert(exist(tibiaSTL,'file')==2, 'Missing: %s', tibiaSTL);

%% ===== OPTIONS ====
trialIndex = 1;                 
useFlexionOffset  = true;
useAnteriorOffset = true;

flipFlexionSign  = true;
flipAnteriorSign = true;

framePause = 0.02;

%% ===== LOAD MAT (robust) =====
S = load(matPath);

trajectories = [];
if isfield(S,'trajectories'), trajectories = S.trajectories; end
if isempty(trajectories) && isfield(S,'Trajectories'), trajectories = S.Trajectories; end
if isempty(trajectories)
    fns = fieldnames(S);
    trajectories = S.(fns{1});
end
if istable(trajectories), trajectories = table2array(trajectories); end
if iscell(trajectories),  trajectories = [trajectories{:}]; end

tr = trajectories(trialIndex);

%% ===== GET FIRST ROW OF TIBIOFEMORAL KINEMATICS =====
K = tr.Kinematics;
if isfield(K,'tibiofemoral') && ~isempty(K.tibiofemoral)
    TF = K.tibiofemoral;
elseif isfield(K,'tibiafemoral') && ~isempty(K.tibiafemoral)
    TF = K.tibiafemoral;
else
    error('No tibiofemoral kinematics found in trajectories(%d).Kinematics', trialIndex);
end

if ~istable(TF)
    error('Expected tibiofemoral kinematics to be a table.');
end

row1 = TF(1,:);
vars = TF.Properties.VariableNames;

flexion  = row1{1, strcmpi(vars,'flexion')};    % deg
anterior = row1{1, strcmpi(vars,'anterior')};   % mm

if flipFlexionSign,  flexion  = -flexion;  end
if flipAnteriorSign, anterior = -anterior; end

fprintf('Row1 flexion  = %.4f deg\n', flexion);
fprintf('Row1 anterior = %.4f mm\n',  anterior);

%% ===== BUILD CONSTANT OFFSET TRANSFORM (ABOUT ORIGIN) =====
Tcorr = eye(4);

if useFlexionOffset
    th = deg2rad(flexion);
    R = [ 1  0        0;
          0  cos(th) -sin(th);
          0  sin(th)  cos(th) ];
    Tcorr(1:3,1:3) = R;
end

if useAnteriorOffset
    % +Y is anterior (as per your definition)
    Tcorr(1:3,4) = [0; anterior; 0];
end

% We want to REMOVE this initial offset from the motion,
% so we will apply inv(Tcorr) to the motion matrices.

TcorrInv = inv(Tcorr);

%% ===== GET MOTION MATRICES (RELATIVE) =====
% fTt = tibia expressed in femur coordinate system (4x4xN)
Tstruct = tr.Transform;
if ~isfield(Tstruct,'fTt') || isempty(Tstruct.fTt)
    error('No fTt found in trajectories(%d).Transform', trialIndex);
end

fTt = Tstruct.fTt;
nFrames = size(fTt,3);

%% ===== APPLY OFFSET TO THE MATRICES (NOT THE STL) =====
% Corrected: fTt_corr = inv(Tcorr) * fTt
fTt_corr = zeros(size(fTt));
for k = 1:nFrames
    fTt_corr(:,:,k) = TcorrInv * fTt(:,:,k);
end

%% ===== CONVERT TO "FEMUR IN TIBIA" FOR PLOTTING (TIBIA FIXED) =====
% If fTt is "tibia in femur", then inv(fTt) is "femur in tibia".
tTf = zeros(size(fTt_corr));
for k = 1:nFrames
    tTf(:,:,k) = inv(fTt_corr(:,:,k));
end

%% ===== LOAD STLs (stlread only) =====
Sf = stlread(femurSTL);
St = stlread(tibiaSTL);

Vm = Sf.Points;  Fm = Sf.ConnectivityList;
Vt = St.Points;  Ft = St.ConnectivityList;

%% ===== PLOT SETUP =====
figure('Name','Tibia fixed, femur moving (offset applied to matrices)'); hold on;
axis equal; grid on; view(3);
xlabel('X (medial)'); ylabel('Y (anterior)'); zlabel('Z (superior)');

% Tibia fixed in its STL coordinates
patch('Faces',Ft,'Vertices',Vt,'FaceAlpha',0.20,'EdgeColor','none');

% Femur handle (will update vertices)
hFemur = patch('Faces',Fm,'Vertices',Vm,'FaceAlpha',0.50,'EdgeColor','none');

%% ===== ANIMATE =====
for k = 1:nFrames
    Tk = tTf(:,:,k);
    Rk = Tk(1:3,1:3);
    tk = Tk(1:3,4)';

    Vm_k = (Rk * Vm')' + tk;

    set(hFemur,'Vertices',Vm_k);
    title(sprintf('Trial %d | Frame %d / %d', trialIndex, k, nFrames));
    drawnow;
    pause(framePause);
end
