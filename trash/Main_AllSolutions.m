% Defining the parameters in the Hamiltonian:
%G = importdata('G.mat');
G = importdata('G_longer.mat');
M = 12;
N = 6;
Eps = (1:M)*2;
x0 = zeros(1,M+1/2*M*(M-1));


coeffs = [0.1 0.3 0.500:0.1:2.00 2.50 3.00];

%%
%x0 = solutions(11,:);
%x0 = zeros(1,M+1/2*M*(M-1));
%%
coeffs = [0.1, 0.3, 0.500:0.1:1.90 1.999 2.499 3.006 4.00:7.00];

for n = 1:10
    i = coeffs(n);
%     filename = ['eta_', num2str(M), 'L', num2str(N), 'P_', num2str(i), '.mat'];
%     eta = importdata(filename);
%     eta = eta';    

    AGP_rawData_directory = ...
    '~/Documents/MATLAB codes/AGP raw data/12 Levels/';
    filename = ['Etas/eta_', num2str(M), 'L', ...
        num2str(N), 'P_', num2str(i), '.mat'];
    address = [AGP_rawData_directory, filename];
    eta = importdata(address); 

    tic;
    solutions(n,:) = ModifiedBroyden(@(x) Equations(x, eta', Eps, N, G(n)), x0);
    time(n) = toc;
    
    [A1, A2] = makeAlpha(solutions(n,:), M);
    E(n) = Energy(eta, Eps, N, G(n), A1, A2);
       
    x0 = solutions(n,:); 
    disp(n); 
end
%% Gets energy , <Np(H-E)>, <NpNq(H-E)>
k = 5;

i = coeffs(k);
filename = ['eta_', num2str(M), 'L', num2str(N), 'P_', num2str(i), '.mat'];
eta = importdata(filename);
eta = eta'; 

[A1, A2] = makeAlpha(solutions(k,:), M);
p = 1; q= 2;
NpH(eta, Eps, N, G(k), A1, A2, p)-E(k)*Np(eta, N, p)
NpNqH(eta, Eps, N, G(k), A1, A2, [p,q])-E(k)*NpNq(eta, N, [p,q])

%% Defining variables for the plots
Ec_JAGP = (E-E_HF)./(E_FCI - E_HF);
Ec_AGP = (E_PBCS-E_HF)./(E_FCI - E_HF);
E_diff_JAGP = E - E_FCI;
E_diff_AGP = E_PBCS - E_FCI;
x = [0.1 0.3 0.500:0.1:2.00 2.50 3.00];

%% Plot the Energy difference
figure(1)
p = plot(x, E_diff_JAGP, x, E_diff_AGP, x, zeros(1,20));
title([num2str(M), ' levels ', num2str(N), ' pairs']);

p(1).Marker = 'o';
p(1).MarkerFaceColor = 'b';
p(1).DisplayName = 'JAGP';

p(2).Marker = 'o';
p(2).MarkerFaceColor = 'r';
p(2).DisplayName = 'AGP';

p(3).LineStyle = '--';
p(3).Color = 'k';

xlabel('G/G_c')
ylabel('(E - E_{FCI}) / \Delta\epsilon')
%% Plot the Energy fraction
figure(2)
p = plot(x, Ec_JAGP, x, Ec_AGP, x, ones(1,20));
title([num2str(M), ' levels ', num2str(N), ' pairs']);

p(1).Marker = 'o';
p(1).MarkerFaceColor = 'b';
p(1).DisplayName = 'JAGP';

p(2).Marker = 'o';
p(2).MarkerFaceColor = 'r';
p(2).DisplayName = 'AGP';

p(3).LineStyle = '--';
p(3).Color = 'k';

xlabel('G/G_c')
ylabel('E_c / E_c^{FCI} ')