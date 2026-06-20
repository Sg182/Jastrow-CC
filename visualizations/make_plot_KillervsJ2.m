%% Input the following
clear; clc;

% system size
M = 8;
N = M/2;

% save catagory
save_cat = 'Killer_vs_NN';

% name of the theory ('J1J2', 'J1'): 
plotname = {'<Kpq Hbar>=0', '<NpNq(Hbar-E)>=0'};

% Put 'true' to save the plot:
toSave = true;

%% Loads the memeory (do not alter)

% Path to the solutions of J2
PATH_load = ['../outputs/J2_killer/', ...
    num2str(M), 'L', num2str(N), 'P', '/'];

% Loads and extracts data
solutoins = importdata([PATH_load, '/Final.mat']);
E_plot = solutoins.E_plot;
G_Gc = E_plot.G_Gc;
E_J2_killer = solutoins.E;
range = solutoins.range;

% Path to the solutions 
PATH_load = ['../outputs/', 'J2', '/', ...
    num2str(M), 'L', num2str(N), 'P', '/'];

% Loads and extracts data
solutoins = importdata([PATH_load, '/Final.mat']);
E_J2_NN = solutoins.E;

% Array of both energies 
E = [E_J2_killer, E_J2_NN];
error = (E_J2_killer - E_J2_NN)./(E_J2_killer + E_J2_NN + eps);

%% Makes energy error plot
Names = plotname;
fig = Make_Energy_MultiPlot(G_Gc, E_plot, E, Names, range);
h = get(gca, 'Children');
set(h(2), 'Marker', '*');

if toSave
    % Makes a directory to store the plots
    PATH_plot = ['../outputs/plots/', save_cat, '/'];
    if ~exist(PATH_plot)
        mkdir(PATH_plot)
    end
    
    % Saves it
    filename = [PATH_plot , ...
        'errE_', '_KvsNpNq_', num2str(M), 'L', num2str(N), 'P'];
    saveas(fig, [filename, '.fig']);
    saveas(fig, [filename, '.pdf']);
end

%% Makes energy error plot
Names = plotname;
fig = Make_corrEnergy_MultiPlot(G_Gc, E_plot, E, Names, range);
h = get(gca, 'Children');
set(h(2), 'Marker', '*');

if toSave
    % Makes a directory to store the plots
    PATH_plot = ['../outputs/plots/', save_cat, '/'];
    if ~exist(PATH_plot)
        mkdir(PATH_plot)
    end
    
    % Saves it
    filename = [PATH_plot , ...
        'corrE_', '_KvsNpNq_', num2str(M), 'L', num2str(N), 'P'];
    saveas(fig, [filename, '.fig']);
    saveas(fig, [filename, '.pdf']);
end
