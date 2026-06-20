% Define a systems size
clear; clc;

M = 6;
N = M/2;

% Define a range
range6 = 3:3:60;
range8 =  [1,3:3:33, 33:2:39, 42:3:60];
range12 = [3:3:27, 33:2:39, 42:3:60];
range16 = [3:3:33, 35:38, 40, 42:3:60];
range40 = [3:3:30, 33:38, 40, 42:3:60];
range20 = range16;
% range = range12(5:end);
range = range8;

% The path to the directory where the eta's are stored
PATH_rawData = '/home/ak88/Documents/MATLAB codes/AGP RDMs/';
PATH_rawData  = [PATH_rawData, num2str(M), ' Levels/'];

% Adds the needed subdirectories
addpath('equations', 'features', 'optimization', ...
    'visualizations', 'outputs')
maxNumCompThreads(8);

% Pick a name for this run
TheoryName = 'J2_complex';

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
x0 = zeros(1, Edim) + 1i;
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
% diary(diaryfile)
% diary on

for n = flip(range)
    
    % Extracts eta
    loadRDMs;
    eta = eta*(1 + 1i*1e-7);
    
    % Runs the optimization
    options = optimoptions('fsolve','Display','iter', ...
            'FunctionTolerance', 6e-7);
    tic;
    amplitudes(n,:) = fsolve(@(x) ...
        Equations_J2(x, eta, 2*Eps, N, G(n)), x0, options);
    time(n) = toc;
%     tic;
%     amplitudes(n,:) = ModifiedBroyden(@(x) ...
%         Equations_J2(x, eta, 2*Eps, N, G(n)), x0);
%     time(n) = toc;
    
    % Computes the energy
    J2_amps = makeAlpha2(amplitudes(n,:), M);
    E(n) = Energy(eta, 2*Eps, N, G(n), J1_amps , J2_amps);
    
    x0 = amplitudes(n,:); 
end

% Saves stuff
% SaveWorkspace;
% diary off

%% Makes energy error plot
Names = {'J_2-complx'};
Make_Energy_MultiPlot(G_Gc, E_plot, E, Names, range);

% Makes correlation energy plot
Names = {'J_2-complx'};
Make_corrEnergy_MultiPlot(G_Gc, E_plot, E, Names, range);