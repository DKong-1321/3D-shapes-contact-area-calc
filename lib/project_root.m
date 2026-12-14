function root = project_root()
% PROJECT_ROOT  Absolute path of the repository root (the folder holding main.m).
% Lets scripts in experiments/ find data/, model/ and results/ wherever they are run from.
root = fileparts(fileparts(mfilename('fullpath')));
end
