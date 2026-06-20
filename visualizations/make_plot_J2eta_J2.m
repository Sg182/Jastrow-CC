%% Input the following
clear; clc;

% system size
M = 12;
N = M/2;

% save catagory
save_cat = 'eta_and_J2';

% name of the theory ('J1J2', 'J1'): 
plotname = {'Etas with J2', 'J2 alone'};

% Put 'true' to save the plot:
toSave = true;

%% Loads the memeory (do not alter)

% Path to the solutions of J2
PATH_load = ['../outputs/eta_and_J2/', ...
    num2str(M), 'L', num2str(N), 'P', '/'];

% Loads and extracts data
solutoins = importdata([PATH_load, '/Final.mat']);
E_plot = solutoins.E_plot;
G_Gc = E_plot.G_Gc;
E_new = solutoins.E;
range = solutoins.range;

% Path to the solutions 
PATH_load = ['../outputs/', 'J2', '/', ...
    num2str(M), 'L', num2str(N), 'P', '/'];

% Loads and extracts data
solutoins = importdata([PATH_load, '/Final.mat']);
E_J2 = solutoins.E;

% Array of both energies 
E = [E_new, E_J2];
error = (E_new - E_J2)./(E_new + E_J2 + eps);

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
