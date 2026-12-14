%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%             READ ME
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Patellofemoral joint contact area from CT and optical tracking.
% MEng dissertation, Imperial College London (2025-26), Dohoo Kim.
%
% This is the single entry point. Every stage lives in its own file:
%
%   main.m                  <== run this
%   defaults.m              settings and run flags (edit these, not the scripts)
%   lib/                    reusable functions
%   ├───contact/            contact-area algorithm (computeContactArea_STS*)
%   ├───mesh/               STL loading and mesh structs
%   ├───transforms/         rigid-body transforms and shape placement
%   └───visualise/          plotting helpers
%   experiments/            one script per study, called from here
%   ├───verification/       analytical shapes (cube, sphere, cylinder, groove)
%   ├───convergence/        mesh convergence and tolerance sweeps
%   ├───cylinder/           3D-printed cylinder rig with optical tracking
%   ├───tracking_error/     digitisation and camera-motion error budget
%   └───knee/               knee contact from CT surfaces and tracking transforms
%   model/  data/  results/
%
% Optical tracking kinematics use the lab's OpticalTracking library, which is
% not included here. Place it in external/OpticalTracking/ to run the
% cylinder and tracking-error stages.

clc; close all;

%% Load default configuration. Check ./defaults.m to choose which stages run.
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'lib')));
config = defaults();

%% Verification against analytical contact areas
if config.run.verification
    run_stage(config, 'verification', 'main_sphere_cube.m');
    run_stage(config, 'verification', 'main_cube_cyl.m');
    run_stage(config, 'verification', 'main_cyl_cyl.m');
    run_stage(config, 'verification', 'Spheregroove.m');
end

%% Mesh convergence and tolerance sensitivity
if config.run.convergence
    run_stage(config, 'convergence', 'mesh_sensitivity.m');
    run_stage(config, 'convergence', 'tolerance_sweep_singlepose.m');
end

%% Cylinder rig (optical tracking)
if config.run.cylinder
    run_stage(config, 'cylinder', 'Cylinder_experiment.m');
end

%% Optical tracking error budget
if config.run.tracking_error
    run_stage(config, 'tracking_error', 'analyse_tracking_error.m');
    run_stage(config, 'tracking_error', 'analyse_digitisation_tracking_error.m');
end

%% Knee contact through the flexion arc
if config.run.knee
    run_stage(config, 'knee', 'knee_contact.m');
end

disp("Done.");

%% ------------------------------------------------------------------------
function run_stage(config, stage, script)
% Runs one experiment script in its own workspace so that its
% `clear` calls do not wipe main.m's variables.
fprintf('\n=== %s / %s ===\n', stage, script);
if config.debug
    run(fullfile(config.paths.experiments, stage, script));
else
    try
        run(fullfile(config.paths.experiments, stage, script));
    catch err
        warning('%s/%s failed: %s', stage, script, err.message);
    end
end
end
