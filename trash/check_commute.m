% This script checks if <[Hbar,Np]>=0 is statisfied after convergence.
%% Input the following
clear; clc;

% system size
M = 20;
N = M/2;

% Adds the needed subdirectories
addpath('equations-fortran', 'features', 'optimization', ...
    'visualizations', 'outputs')

%
% Path to the solutions of J2
PATH_load = ['outputs/eta_and_J2/', ...
    num2str(M), 'L', num2str(N), 'P', '/'];

% Loads and extracts data
solutoins = importdata([PATH_load, '/Final.mat']);
amps = solutoins.amplitudes;
% [eta_new, alpha2] = makeAlpha(amplitudes(n,:), M);
J2_amps = solutoins.J2_amps;
eta_mat = solutoins.new_eta_mat;
range = solutoins.range;
E_plot = solutoins.E_plot;
G_Gc = E_plot.G_Gc;
G = E_plot.G;

% Other variables
Eps = (1:M)*2;
alpha1 = zeros(1,M);

%%
tol = 1E-8;
for n=11:60
    for p=1:M
        [eta, alpha2] = makeAlpha(amps(n,:), M);
        eta = gem_normnalizer(eta, N);
        val1 = NpH(eta, Eps, N, G(n), alpha1, alpha2, p);
        val2 = HNp(eta, Eps, N, G(n), alpha1, alpha2, p);
        err = val1 - val2;

        if abs(err)>tol
            disp('error found')
            disp([err, n])
        end
    end
end