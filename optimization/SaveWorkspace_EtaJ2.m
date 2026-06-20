% ** Description **
% This script saves the variables in the current workspace in both the
% solutions history and the current directory. 

% Create a cell named solutions
solutions = {};

% System info 
solutions.M = M;
solutions.N = N;
solutions.range = range;
solutions.E_plot = E_plot;

% After optimization
solutions.E = E;
solutions.time = time;
solutions.amplitudes = amplitudes;
solutions.J2_amps = J2_amps;
solutions.new_eta_mat = new_eta_mat;

%% Save the "solutions" cell

% Save a copy in the solution history 
filename = [char(datetime), '.mat'];
save([PATH_save, filename], 'solutions')

% Clear all the variables made in this script  
clearvars PATH_save solutions