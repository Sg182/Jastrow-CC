%% Input the following
clear; clc;

% system size
M = 8;
N = M/2;

% name of the theory ('J1J2', 'J1'): 
plotname = {'Eta + J2 complex', 'Eta + J2','J2'};

% Put 'true' to save the plot:
toSave = true;

%% Loads the memeory (do not alter)

% Path to the solutions of Eta + J2-complex
PATH_load = ['../outputs/eta_and_J2_complex/', ...
    num2str(M), 'L', num2str(N), 'P', '/'];
solutoins = importdata([PATH_load, '/Final.mat']);
E_plot = solutoins.E_plot;
G_Gc = E_plot.G_Gc;
E_J2_complex = real(solutoins.E);
range = solutoins.range;

% Path to the solutions of J2
PATH_load = ['../outputs/eta_and_J2/', ...
    num2str(M), 'L', num2str(N), 'P', '/'];
solutoins = importdata([PATH_load, '/Final.mat']);
E_J2_real = solutoins.E;

% Path to the solutions of J2
PATH_load = ['../outputs/J2/', ...
    num2str(M), 'L', num2str(N), 'P', '/'];
solutoins = importdata([PATH_load, '/Final.mat']);
E_J2 = solutoins.E;

% Array of both energies 
E = [E_J2_complex, E_J2_real, E_J2];
error = (E_J2 - E_J2_complex)./(E_J2 + E_J2_complex + eps);

%% Makes energy error plot
Names = plotname;
fig = Make_Energy_MultiPlot(G_Gc, E_plot, E, Names, range);
fig.CurrentAxes.Children(2).set('Marker', '^', 'LineStyle', '-')
fig.CurrentAxes.Children(3).set('Marker', 'x', 'LineStyle', '-')
title(['Energy error: ', num2str(M), ' levels, ', num2str(N), ' pairs']);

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
fig.CurrentAxes.Children(2).set('Marker', '*')
title([num2str(M), ' levels, ', num2str(N), ' pairs']);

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
