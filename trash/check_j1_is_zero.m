clear; clc;

% system size
M = 12;
N = M/2;

% name of the theory ('J1J2', 'J1'): 
TheoryName = 'J2_killer';

%% load data
% Path to the solutions of J2
PATH_load = ['outputs/', TheoryName, '/', ...
    num2str(M), 'L', num2str(N), 'P', '/'];

% Loads and extracts data
solutoins = importdata([PATH_load, '/Final.mat']);
E_plot = solutoins.E_plot;
G_Gc = E_plot.G_Gc;
G = E_plot.G;
J1_optim = solutoins.J1_amps;
J2_optim = solutoins.J2_amps;
range = solutoins.range;

% Initialize other variables  
PATH_rawData = '/home/ak88/Documents/MATLAB codes/AGP RDMs/';
PATH_rawData  = [PATH_rawData, num2str(M), ' Levels/'];
Eps = (1:M);
norm_array = zeros(length(range),1);
E = zeros(length(range),1);

% Adds the needed subdirectories
addpath('equations-fortran', 'features', 'optimization', ...
    'visualizations', 'outputs')

%% Check J1 values


for n = flip(range)
    
    % Extracts eta
    loadRDMs;
    
%     J2_optim = makeAlpha2(solutoins.amplitudes(n,:), M);
%     J1_optim = zeros(1,M);
%     [E(n), amplitudes] = wrapper_J1J2(...
%         [M, N], Eps, G(n), eta, z02, z04, J1_optim, J2_optim);    
    
    % Runs computes the amplitudes 
    [E(n), amplitudes] = wrapper_J1J2(...
        [M, N], Eps, G(n), eta, z02, z04, J1_optim(n,:,:), J2_optim(n,:,:));
    
    % The norm
    norm_array(n) = norm(amplitudes(1:M), 2);
end

%%
disp("The values of the norms are: ")
disp(norm_array)

%%
Names = {'J2'};
Make_Energy_MultiPlot(G_Gc, E_plot, E, Names, range);