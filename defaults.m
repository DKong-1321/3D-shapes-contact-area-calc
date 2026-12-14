function config = defaults()
% These are sensible defaults.
% Please read them anyway, especially Run flags.

%% Paths
config.paths.root        = project_root();
config.paths.lib         = fullfile(config.paths.root, 'lib');
config.paths.experiments = fullfile(config.paths.root, 'experiments');
config.paths.model       = fullfile(config.paths.root, 'model');
config.paths.data        = fullfile(config.paths.root, 'data');
config.paths.results     = fullfile(config.paths.root, 'results');
config.paths.external    = fullfile(config.paths.root, 'external', 'OpticalTracking');

%% Run flags: which stages main.m runs
config.run.verification   = true;  % Analytical shape tests. No external data needed.
config.run.convergence    = false; % Slow: remeshes repeatedly.
config.run.cylinder       = false; % Needs external/OpticalTracking and data/cylinders.mat.
config.run.tracking_error = false; % Needs external/OpticalTracking and data/matlab 2.mat.
config.run.knee           = false; % Needs CT surfaces in model/ and tracking transforms in data/.

config.debug = false; % true: stop on the first error instead of warning and continuing.

%% Optional external library
if isfolder(config.paths.external)
    addpath(genpath(config.paths.external));
end
end
