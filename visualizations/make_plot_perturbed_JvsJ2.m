%% Input the following
clear; clc;

% system size
M = 12;
N = M/2;

% name of the theory ('J1J2', 'J1'): 
% plotname = {'J2 perturbed eta', 'J1+J2 perturbed eta'};
plotname = {'J2 perturbed', 'J1+J2 perturbed', 'J1+J2'};

% Put 'true' to save the plot:
toSave = true;

%% Loads the memeory (do not alter)

% Path to the solutions of J2
PATH_load = ['../outputs/perturbed/', 'J2', '/', ...
    num2str(M), 'L', num2str(N), 'P', '/'];

% Loads and extracts data
solutoins = importdata([PATH_load, '/Final.mat']);
E_plot = solutoins.E_plot;
G_Gc = E_plot.G_Gc;
E_J2 = solutoins.E;
range = solutoins.range;

% Path to the solutions 
PATH_load = ['../outputs/perturbed/', 'J1J2', '/', ...
    num2str(M), 'L', num2str(N), 'P', '/'];

% Loads and extracts data
solutoins = importdata([PATH_load, '/Final.mat']);
E_J1J2 = solutoins.E;

% Path to the solutions 
PATH_load = ['../outputs/', 'J1J2', '/', ...
    num2str(M), 'L', num2str(N), 'P', '/'];

% Loads and extracts data
solutoins = importdata([PATH_load, '/Final (copy).mat']);
E_J1J2_unperturbed = solutoins.E;

% Array of both energies 
E = [E_J2, E_J1J2, E_J1J2_unperturbed];
error = (E_J2 - E_J1J2)./(E_J2 + E_J1J2 + eps);

%% Makes energy error plot
Names = plotname;
fig = Make_Energy_MultiPlot(G_Gc, E_plot, E, Names, range);

if toSave
    % Makes a directory to store the plots
    PATH_plot = ['../outputs/plots/perturbed/'];
    if ~exist(PATH_plot)
        mkdir(PATH_plot)
    end
    
    % Saves it
    filename = [PATH_plot , ...
        'errE_', '_JvsJ2_', num2str(M), 'L', num2str(N), 'P'];
    saveas(fig, [filename, '.fig']);
    saveas(fig, [filename, '.pdf']);
end

%% Makes energy error plot
Names = plotname;
fig = Make_corrEnergy_MultiPlot(G_Gc, E_plot, E, Names, range);

if toSave
    % Makes a directory to store the plots
    PATH_plot = ['../outputs/plots/perturbed/'];
    if ~exist(PATH_plot)
        mkdir(PATH_plot)
    end
    
    % Saves it
    filename = [PATH_plot , ...
        'corrE_', '_JvsJ2_', num2str(M), 'L', num2str(N), 'P'];
    saveas(fig, [filename, '.fig']);
    saveas(fig, [filename, '.pdf']);
end
