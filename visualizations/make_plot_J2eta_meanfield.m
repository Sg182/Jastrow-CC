%% Input the following
clear; clc;

% system size
M = 40;
N = M/2;

% save catagory
save_cat = 'EtaJ2_meanfield';

% name of the theory, e.g. ('J1J2', 'J1'): 
plotname = {'ST-J_2 AGP mean-field'};

% Put 'true' to save the plot:
toSave = true;

%% Loads the memeory (do not alter)

% Path to the solutions of J2
PATH_load = ['../outputs/eta_and_J2/', ...
    num2str(M), 'L', num2str(N), 'P', '/'];

% Loads and extracts data
solutoins = importdata([PATH_load, '/Final.mat']);
E_plot = solutoins.E_plot;
G = E_plot.G;
G_Gc = E_plot.G_Gc;
new_eta_mat = solutoins.new_eta_mat;
range = solutoins.range;

% Computes the mean-field energy
addpath('../features')
MF_E = zeros(60,1);
epsiolon = (1:M);
for n=range
    eta = new_eta_mat(n,:);
    MF_E(n) = pairing_energy(eta , N, epsiolon, G(n));
end

%% Makes energy error plot
Names = plotname;
fig = Make_Energy_MultiPlot(G_Gc, E_plot, MF_E, Names, range);
h = get(gca, 'Children');
set(h(2), 'Marker', 's', 'LineStyle', '-');
title([num2str(M), ' levels, ', num2str(N), ' pairs']);

if toSave
    % Makes a directory to store the plots
    PATH_plot = ['../outputs/plots/', save_cat, '/'];
    if ~exist(PATH_plot)
        mkdir(PATH_plot)
    end
    
    % Saves it
    filename = [PATH_plot , ...
        'errE_', save_cat, '_' num2str(M), 'L', num2str(N), 'P'];
    saveas(fig, [filename, '.fig']);
    saveas(fig, [filename, '.pdf']);
end

%% Makes energy error plot
Names = plotname;
fig = Make_corrEnergy_MultiPlot(G_Gc, E_plot, MF_E, Names, range);
h = get(gca, 'Children');
set(h(2), 'Marker', 's', 'LineStyle', '-');
title([num2str(M), ' levels, ', num2str(N), ' pairs']);

if toSave
    % Makes a directory to store the plots
    PATH_plot = ['../outputs/plots/', save_cat, '/'];
    if ~exist(PATH_plot)
        mkdir(PATH_plot)
    end
    
    % Saves it
    filename = [PATH_plot , ...
        'corrE_', save_cat, '_' , num2str(M), 'L', num2str(N), 'P'];
    saveas(fig, [filename, '.fig']);
    saveas(fig, [filename, '.pdf']);
end