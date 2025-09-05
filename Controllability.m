
%% Test script for controllability_algorithm
% This script demonstrates how to use the updated controllability_algorithm
% for a simple nonlinear system with two states and two inputs.

% Add the folder to MATLAB path if needed
% addpath(genpath(pwd));


% Define symbolic variables for the new system
syms x1 x2 x3 x4 real
x = [x1; x2; x3; x4];

% Define control vector field g(u)
g = [x1;
	1;
	0;
	x3];
g_list = {g};

% Define drift vector field f(u)
f = [x1*x3 + x2*exp(x2);
	x3;
	x4 - x2*x3;
	x3^2 + x2*x4 - x2^2*x3];

% Point to evaluate controllability (choose origin)
x0 = [0; 0; 0; 0];

% Run the algorithm
[is_controllable, controllability_rank, Delta, Delta_rank, phi, new_coords] = controllability_algorithm(f, g_list, x, x0);

% Display results
fprintf('Is controllable: %d\n', is_controllable);
fprintf('Controllability rank: %d\n', controllability_rank);

