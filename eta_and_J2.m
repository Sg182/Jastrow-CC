% Define a systems size
clear; clc;

M = 40;
N = M/2;
maxNumCompThreads(40); % num. cores in the parallel run

% Define a range
range6 = 3:3:60;
range8 = [1,3:3:33, 33:2:39, 42:3:60];
range12 = [3:3:30, 33:2:39, 42:3:60];
range16 = [3:3:33, 35:38, 40, 42:3:60];
range40 = [3:3:30, 33:38, 40, 42:3:60];
range20 = range16;
range = range40;

% The path to the directory where the eta's are stored
PATH_rawData = '/home/ak88/Documents/MATLAB codes/AGP RDMs/';
PATH_rawData  = [PATH_rawData, num2str(M), ' Levels/'];

% Adds the needed subdirectories
addpath('equations-fortran', 'equations', 'features', 'optimization', ...
    'visualizations', 'outputs')

% Pick a name for this run
TheoryName = 'eta_and_J2';

%% Initialize needed variables 

% Effective dimension
Edim = M*(M+1)/2;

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
new_eta_mat = zeros(G_dim, M);
alpha1 = zeros(1,M);
J2_amps = zeros(G_dim, M,M);
time = zeros(G_dim, 1);
x0 = zeros(1, Edim);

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
    
    % Extracts eta
    loadRDMs;
    
    % Runs the optimization
    tic;
    x0(1:M) = eta;
    amplitudes(n,:) = ModifiedBroyden(@(x) ...
        Equations_J2eta(x, Eps*2, N, G(n)), x0);
    time(n) = toc;
    
    % Computes the energy
    [eta_new, alpha2] = makeAlpha(amplitudes(n,:), M);
    J2_amps(n,:,:) = alpha2;
    eta_new = gem_normnalizer(eta_new, N);
    new_eta_mat(n,:)= eta_new;
    E(n) = Energy(eta_new, Eps*2, N, G(n), alpha1, alpha2);
    
    x0 = amplitudes(n,:); 
end

% Saves stuff
save([date,'_', num2str(M), 'L.mat'])
SaveWorkspace_EtaJ2;
diary off

%% Makes energy error plot
Names = {'J2'};
Make_Energy_MultiPlot(G_Gc, E_plot, E, Names, range);
 
%% Makes correlation energy plot
Names = {'J2'};
Make_corrEnergy_MultiPlot(G_Gc, E_plot, E, Names, range);