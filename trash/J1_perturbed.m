% Define a systems size
clear; clc;

M = 12;
N = M/2;

% Define a range
range6 = 3:3:60;
range8 = [1,3:3:33, 33:2:39, 42:3:60];
range12 = [3:3:30, 33:2:39, 42:3:60];
range16 = [3:3:33, 35:38, 40, 42:3:60];
range20 = range16;
range = range12;

% The path to the directory where the eta's are stored
PATH_rawData = '/home/ak88/Documents/MATLAB codes/AGP RDMs/';
PATH_rawData  = [PATH_rawData, num2str(M), ' Levels/'];

% Adds the needed subdirectories
% addpath('equations-fortran', 'features', 'optimization', ...
%     'visualizations', 'outputs')
addpath('equations', 'features', 'optimization', ...
    'visualizations', 'outputs')

% Pick a name for this run
TheoryName = 'J1';

%% Initialize needed variables 

% Effective dimension
Edim = M;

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
J2_amps = zeros(M, M);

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
% diary(diaryfile)
% diary on

Epbcs = zeros(G_dim , 1);
cnst = rand(1)*1e-2;%5*1e-2;
for n = flip(range)

    % loads the eta and RDMs
    loadRDMs;
    % cnst = rand(1,M)*1e-2;
    eta = eta + sign(eta)*cnst;
    eta = gem_normnalizer(eta, N);
    Epbcs(n) = pairing_energy(eta, N, Eps, G(n));
    
    % Runs the optimization
    tic;
    amplitudes(n,:) = ModifiedBroyden(@(x) ...
        Equations_J1(x, eta, 2*Eps, N, G(n)), x0);
    time(n) = toc;
    
    % Computes the energy
    J1_amps = amplitudes(n,:); 
    E(n) = Energy(eta, 2*Eps, N, G(n), J1_amps , J2_amps);
end

% Saves stuff
% SaveWorkspace;
% diary off

%% Makes energy error plot
% Names = {'J_1'};
Names = {'J_1', 'Perturbed AGP'};
Make_Energy_MultiPlot(G_Gc, E_plot, [E, Epbcs], Names, range);

% Makes correlation energy plot
% Names = {'J_1 + J_2'};
% Make_corrEnergy_MultiPlot(G_Gc, E_plot, [E, Epbcs], Names, range);