% Define a systems size
clear; clc;
M = 6;
N = M/2;

% Define a range
range = 1:60;

% The path to the directory where the eta's are stored
PATH_rawData = '/home/ak88/Documents/MATLAB codes/AGP RDMs/';
PATH_rawData  = [PATH_rawData, num2str(M), ' Levels/'];

addpath('../equations', '../features');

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
x0 = zeros(1, Edim);

%%
% Extracts eta
n = randi(G_dim); %24
% n = range(end)

c = num2str(G(n), '%+2.2f');
c_Gc = num2str(G_Gc(n), '%+2.2f');

% Import z02:
filename = ['RDMs/2-RDMs/twoRDM_', num2str(M), 'L', ...
    num2str(N), 'P_', num2str(c), '.mat'];
address = [PATH_rawData, filename];
z02 = importdata(address);    

% Import z04:
filename = ['RDMs/4-RDMs/fourRDM_', num2str(M), 'L', ...
    num2str(N), 'P_', num2str(c), '.mat'];
address = [PATH_rawData, filename];
z04 = importdata(address);

filename = ['Etas/Eta_', num2str(M), 'L', ...
    num2str(N), 'P_', num2str(c), '.mat'];
address = [PATH_rawData, filename];
eta = importdata(address);
eta = eta';

%x0 = zeros(1, Edim);
x0 = rand(1, Edim);
J1_amps = zeros(1,M);
J2_amps = makeAlpha2(x0 , M);

%%
% G(n)
tic;
[CPE, CP] = wrapper_J2_pairhopper([M, N], Eps, G(n), eta, z02, z04, J1_amps, J2_amps);
toc

CP
CPE