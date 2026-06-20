%% Input the following
clear; clc;

% system size
M = 40;
N = M/2;

% name of the theory ('J1J2', 'J1'): 
TheoryName = 'J2';
plotname = {'J2'};

% Put 'true' to save the plot:
toSave = true;

%% Loads the memeory (do not alter)

% Path to the solutions 
PATH_load = ['../outputs/', TheoryName, '/', ...
    num2str(M), 'L', num2str(N), 'P', '/'];

% Loads and extracts data
solutoins = importdata([PATH_load, '/Final.mat']);
E_plot = solutoins.E_plot;
G_Gc = E_plot.G_Gc;
E = solutoins.E;
range = solutoins.range;

%% Makes energy error plot
Names = plotname;
fig = Make_Energy_MultiPlot(G_Gc, E_plot, E, Names, range);

if toSave
    % Makes a directory to store the plots
    PATH_plot = [PATH_load, 'plots/'];
    if ~exist(PATH_plot)
        mkdir(PATH_plot)
    end
    
    % Saves it
    filename = [PATH_plot , ...
        'errE_', num2str(M), 'L', num2str(N), 'P'];
    saveas(fig, [filename, '.fig']);
    saveas(fig, [filename, '.pdf']);
end

%% Makes energy error plot
Names = plotname;
fig = Make_corrEnergy_MultiPlot(G_Gc, E_plot, E, Names, range);

if toSave
    % Makes a directory to store the plots
    PATH_plot = [PATH_load, 'plots/'];
    if ~exist(PATH_plot)
        mkdir(PATH_plot)
    end
    
    % Saves it
    filename = [PATH_plot , ...
        'corrE_', num2str(M), 'L', num2str(N), 'P'];
    saveas(fig, [filename, '.fig']);
    saveas(fig, [filename, '.pdf']);
end