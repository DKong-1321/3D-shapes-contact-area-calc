% check_reps.m
% Determine whether the 5 reps per condition contain identical kinematics
% or whether they differ (which would point to per-digitisation pairing).

clear; clc;
S = load('error.mat');
T = S.trajectories;

conditions = {'Static','forward_backwards','side_to_side','up_down'};

for c = 1:numel(conditions)
    cond = conditions{c};
    idx = [];
    for i = 1:numel(T)
        try
            if strcmp(char(T(i).LoadingCondition), cond)
                idx(end+1) = i; %#ok<AGROW>
            end
        catch
        end
    end
    fprintf('\n=== Condition: %s  (trajectories %s) ===\n', ...
        cond, mat2str(idx));

    if numel(idx) < 2, continue; end

    % Compare first frame of femur transform across the 5 reps
    fprintf('First-frame gTfi(1:3,4) per rep (translation, mm):\n');
    for r = 1:numel(idx)
        try
            tr = T(idx(r)).Transform.gTfi(1:3,4,1).';
            fprintf('  rep %d (traj %2d): [%9.4f %9.4f %9.4f]\n', ...
                r, idx(r), tr);
        catch
            fprintf('  rep %d (traj %2d): <cannot read>\n', r, idx(r));
        end
    end

    % Element-wise equality check between rep 1 and reps 2..5
    try
        ref = T(idx(1)).Transform.gTfi;
        for r = 2:numel(idx)
            other = T(idx(r)).Transform.gTfi;
            if isequal(size(ref), size(other))
                d = max(abs(ref(:) - other(:)));
                fprintf('  max |rep1 - rep%d| (gTfi) = %g\n', r, d);
            else
                fprintf('  rep1 and rep%d differ in size\n', r);
            end
        end
    catch ME
        fprintf('  equality check failed: %s\n', ME.message);
    end
end

% Also check digitisation count vs trajectory count
if isfield(S, 'digitisation')
    fprintf('\nN digitisations = %d,  N trajectories = %d\n', ...
        numel(S.digitisation), numel(T));
end