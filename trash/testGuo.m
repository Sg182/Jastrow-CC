%% Input the following
clear; clc;

% system size
M = 8;
N = M/2;
n = 35;

% name of the theory ('J1J2', 'J1'): 
plotname = {'J2', 'J1+J2'};

% Put 'true' to save the plot:
% toSave = true;

%% Loads the memeory (do not alter)

% Path to the solutions of J1+J2
PATH_load = ['./outputs/', 'J1J2', '/', ...
    num2str(M), 'L', num2str(N), 'P', '/'];

% Loads and extracts data
solutoins = importdata([PATH_load, '/Final.mat']);
[J1_12, J2_12] = makeAlpha(solutoins.amplitudes(n,:), M);

% Path to the J2 solutions 
PATH_load = ['./outputs/', 'J2', '/', ...
    num2str(M), 'L', num2str(N), 'P', '/'];

% Loads and extracts data
solutoins = importdata([PATH_load, '/Final.mat']);
% J2 = solutoins.J2_amps;
J2 = solutoins.amplitudes(n,:);

% Array of both energies 
% E = [E_J2, E_J1J2];
% error = (E_J2 - E_J1J2)./(E_J2 + E_J1J2 + eps);

%%
mu = 1;
for p = 1:M
    for q = 1:p-1
        EX = J2(mu)*2;
        CP = (J1_12(p) + J1_12(q))/(N-1) + J2_12(p,q)*2;
        % err(mu) = abs(CP-EX)/abs(CP+EX);
        abs(CP-EX)/abs(CP+EX)
        mu = mu + 1;
    end
end