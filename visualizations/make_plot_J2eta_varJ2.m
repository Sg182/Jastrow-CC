%% Input the following
clear; clc;

% system size
M = 12;
N = M/2;

% save catagory
save_cat = 'eta_and_J2';

% name of the theory ('J1J2', 'J1'): 
plotname = {'Etas and J2', 'J2', 'var-J2AGP'};

% Put 'true' to save the plot:
toSave = false;

%% Loads the memeory (do not alter)

% Path to the solutions of J2
PATH_load = ['../outputs/eta_and_J2/', ...
    num2str(M), 'L', num2str(N), 'P', '/'];

% Loads and extracts data
solutions = importdata([PATH_load, '/Final.mat']);
E_plot = solutions.E_plot;
G_Gc = E_plot.G_Gc;
E_new = solutions.E;
range = solutions.range;

% Path to the J2 solutions 
catname = 'J2';
PATH_load = ['../outputs/', catname, '/', ...
    num2str(M), 'L', num2str(N), 'P', '/'];
solutions = importdata([PATH_load, '/Final.mat']);
E_J2 = solutions.E;

% Path to the varJ2 solutions 
catname = 'varJ2';
inc = 10;
PATH_load = ['../outputs/', catname, '/', ...
    num2str(M), 'L', num2str(N), 'P', '/'];
var_solutions = importdata([PATH_load, '/Tom.mat']);
errE_expJ2 = var_solutions.errE_expJ2(1:inc:length(var_solutions.errE_expJ2));
corE_expJ2 = var_solutions.corE_expJ2(1:inc:length(var_solutions.corE_expJ2));
G_Gc_expJ2 = var_solutions.G_Gc(1:inc:length(var_solutions.G_Gc ));

% Array of both energies 
E = [E_new, E_J2];
error = (E_new - E_J2)./(E_new + E_J2 + eps);

%% Makes energy error plot
Names = plotname;
fig = Make_Energy_MultiPlot(G_Gc, E_plot, E, Names, range);
fig.CurrentAxes.Children(2).set('Marker', 'h')

% Adds variational plot
hold on
p = plot(G_Gc_expJ2, errE_expJ2, '-s');
set(p, 'markerfacecolor', get(p, 'color'), ...
    'MarkerSize', 4, ...
    'DisplayName', 'varJ2-AGP'); 
hold off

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
fig = Make_corrEnergy_MultiPlot(G_Gc, E_plot, E, Names, range);
fig.CurrentAxes.Children(2).set('Marker', 'h')

% Adds variational plot
hold on
p = plot(G_Gc_expJ2, corE_expJ2, '-s');
set(p, 'markerfacecolor', get(p, 'color'), ...
    'MarkerSize', 4, ...
    'DisplayName', 'varJ2-AGP'); 
hold off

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
