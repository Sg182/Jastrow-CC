%% Input the following
clear; clc;

% system size
M = 12;
N = M/2;
iG_array = [40, 45, 50];

% save catagory
save_cat = 'EtaJ2_DelN';

% name of the theory, e.g. ('J1J2', 'J1'): 
plotname = {'ST-J_2 AGP mean-field'};

% Path to AGP etas and RDMs
PATH_rawData = '/home/ak88/Documents/MATLAB codes/AGP RDMs/';
PATH_rawData  = [PATH_rawData, num2str(M), ' Levels/'];

% Put 'true' to save the plot:
toSave = true;

%% Loads the memeory (do not alter)

% Adds some paths
addpath('../features', '../optimization', '../misc data/')

% Path to the solutions of J2
PATH_load = ['../outputs/eta_and_J2/', ...
    num2str(M), 'L', num2str(N), 'P', '/'];

for n = iG_array
    % Exact
    filename = ['OccNum_', num2str(M), 'L', num2str(N),'P.mat'];
    exact_mat = importdata(filename);
    exact_Np =  exact_mat(n,:)';

    % J2 + eta optimizaiton data 
    solutoins = importdata([PATH_load, '/Final.mat']);
    E_plot = solutoins.E_plot;
    G = E_plot.G;
    G_Gc = E_plot.G_Gc;
    new_eta_mat = solutoins.new_eta_mat;
    eta2 = new_eta_mat(n,:).^2;
    targ_Np = zeros(M,1);
    for p=1:M
        targ_Np(p) = 2*eta2(p)*SumESF(eta2, N-1, [p]);
    end
    error_targ = (exact_Np - targ_Np);

    % AGP alone 
    filename = ['Etas/Eta_', num2str(M), 'L', ...
        num2str(N), 'P_', num2str(G(n), '%+2.2f'), '.mat'];
    eta = importdata([PATH_rawData, filename]);
    eta2 = eta.^2;
    AGP_Np = zeros(M,1);
    for p=1:M
        AGP_Np(p) = 2*eta2(p)*SumESF(eta2, N-1, [p]);
    end
    error_agp = (exact_Np - AGP_Np);

    % Plots
    % Smooth interpolation for the dots
    xx_agp = linspace(AGP_Np(1), AGP_Np(end),1000);
    yy_agp = interp1(AGP_Np, error_agp, xx_agp,'spline'); 
    xx_targ = linspace(targ_Np(1), targ_Np(end),1000);
    yy_targ = interp1(targ_Np, error_targ, xx_targ ,'spline'); 

    % Makes the plot 
    fig = figure;
    p = plot(...
        xx_targ, yy_targ, '-', ...
        targ_Np, error_targ, 'bo', ...
        xx_agp, yy_agp, 'r-', ...
        AGP_Np, error_agp, 'ro',...
        AGP_Np, zeros(length(AGP_Np),1), 'k--');
    hold on;

    % Legend
    h = zeros(2, 1);
    h(1) = plot(NaN,NaN,'-ro');
    h(2) = plot(NaN,NaN,'-bo');
    legend(h, 'AGP','J2cc mean-field', 'location', 'nw');
    hold off;

    % labels
    title([num2str(M), ' levels, ', num2str(N),...
        ' pairs; G/Gc ~', num2str(G_Gc(n),2)])
    xlabel('N_p')
    ylabel('\delta N_p = N_p^{(exact)} - N_p')

    % Saves the plot
    if toSave
        % Makes a directory to store the plots
        PATH_plot = ['../outputs/plots/', save_cat, '/'];
        if ~exist(PATH_plot)
            mkdir(PATH_plot)
        end

        % Saves it
        filename = [PATH_plot , ...
            'OccNum_error_', num2str(M), 'L', num2str(N), 'P_', ...
            num2str(G_Gc(n), 3)];
        saveas(fig, [filename, '.fig']);
        saveas(fig, [filename, '.pdf']);
    end
end
