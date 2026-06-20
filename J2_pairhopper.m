% Define a systems size
clear; clc;

M = 8;
N = M/2;

% Define a range
range6 = 3:3:60;
range8 = [1,3:3:33, 33:2:39, 42:3:60];
range12 = [3:3:30, 33:2:39, 42:3:60];
range16 = [3:3:33, 35:38, 40, 42:3:60];
range40 = [3:3:30, 33:38, 40, 42:3:60];
range20 = range16;
% range = range8; %31:60;
range = 1:60;

% The path to the directory where the eta's are stored
PATH_rawData = '/home/ak88/Documents/MATLAB codes/AGP RDMs/';
PATH_rawData  = [PATH_rawData, num2str(M), ' Levels/'];

% Adds the needed subdirectories
addpath('equations-fortran', 'features', 'optimization', ...
    'visualizations', 'outputs')

% Pick a name for this run
TheoryName = 'J2_pairhopper';

%% Initialize needed variables 

% Effective dimension
Edim = M*(M-1)/2;

% Import G:
G = importdata([PATH_rawData, '/G.mat']);
G_dim = length(G);
 
% % Import energy and save it locally as 'E_plot'
E_plot = importdata([PATH_rawData, '/E_plot.mat']);
 
% % Get the array containing G/Gc
G_Gc = E_plot.G_Gc;
 
% Initialize variables  
Eps = (1:M);
E = zeros(G_dim , 1);
amplitudes = zeros(G_dim, Edim);
x0 = zeros(1, Edim);
time = zeros(G_dim, 1);
J1_amps = zeros(1,M);

% Path to save the ouputs
PATH_save = ['outputs/', TheoryName, '/', ...
    num2str(M), 'L', num2str(N), 'P', '/'];
if ~exist(PATH_save)
   mkdir(PATH_save)
end

%Starts diary 
diaryfile = [PATH_save, 'DiaryFile_', char(datetime)];

%% Optimization 

% writes the outputs to a text
diary(diaryfile)
diary on

for n = flip(range)
    
    % loads the eta and RDMs
    loadRDMs;
    
    % Runs the optimization
    tic;
    amplitudes(n,:) = ModifiedBroyden(@(x) ...
        fEquations_J2_pairhopper(x, eta, z02, z04, Eps, N, G(n)), x0);
    time(n) = toc;
    res(n)= norm(fEquations_J2_pairhopper(amplitudes(n,:), eta, z02, z04, ... 
        Eps, N, G(n)), 2);
    
    % Computes the energy
    J2_amps = makeAlpha2(amplitudes(n,:), M);
    E(n) = fEnergy(eta, z02, z04, Eps, N, G(n), J1_amps, J2_amps);    
    
    x0 = amplitudes(n,:); 
end

% Saves stuff
SaveWorkspace;
diary off

%% Makes energy error plot
Names = {'ST-J_2AGP'};
Make_Energy_MultiPlot(G_Gc, E_plot, E, Names, range);
 
% Makes correlation energy plot
Names = {'ST-J_2AGP'};
Make_corrEnergy_MultiPlot(G_Gc, E_plot, E, Names, range);

%% 
semilogy(G_Gc(range)', res(range), '-o','MarkerFaceColor',[0 0.447 0.741]);
grid on

