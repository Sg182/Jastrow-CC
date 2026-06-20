% Specify the number of levels and pairs 
clear; clc;
M = 20;
N = M/2;

% The path to the directory where the eta's and RDMS will be stored:
PATH_rawData = '/home/ak88/Documents/MATLAB codes/AGP RDMs/';
PATH_rawData  = [PATH_rawData, num2str(M), ' Levels/'];

%% Initialize needed variables 

% Effective dimension
Edim = M*(M-1)/2;

% Import G:
G = importdata([PATH_rawData, '/G.mat']);
G_dim = length(G);

% Import energy and save it locally as 'E_plot'
E_plot = importdata([PATH_rawData, '/E_plot.mat']);

% Get the array containing G/Gc
G_Gc = E_plot.G_Gc;

% Initialize variables  
Energy = zeros(G_dim , 1);
Amplitudes = zeros(Edim, G_dim );
Res_norm= zeros(G_dim , 1);
Amp_norm= zeros(G_dim , 1);
Total_iterations= zeros(G_dim , 1);
w = zeros(M, M);


%% Parameters of the algorithm
display_precision = 10;
p = inf;
lambda = 1.7E-1;
%pinv_tol = 1E-2;
stopTol = 1E-9;
smallest_norm = 1;

%% Iterate over different values of G

% By removing this term outside the loop the algorithm uses the solutions 
% at the previous G values  
u = zeros(M*(M-1)/2, 1);   

% Specify a range
Range = 50 : -1 : 1;

tic;
for i = Range 
    c = num2str(G(i), '%+2.2f');
    c_Gc = num2str(G_Gc(i), '%+2.2f');
    
    % Import z02:
    filename = ['RDMs/2-RDMs/twoRDM_', num2str(M), 'L', ...
        num2str(N), 'P_', num2str(c, '%+2.2f'), '.mat'];
    
    address = [PATH_rawData, filename];
    z02 = importdata(address);
    
    % Import z04:
    filename = ['RDMs/4-RDMs/fourRDM_', num2str(M), 'L', ...
        num2str(N), 'P_', num2str(c), '.mat'];
    address = [PATH_rawData, filename];
    z04 = importdata(address);
    
    % Import z06:
%     filename = ['RDMs/6-RDMs/sixRDM_', num2str(M), 'L', ...
%         num2str(N), 'P_', num2str(c), '.mat'];
%     address = [PATH_rawData, filename];
%     z06 = importdata(address); 
    
    filename = ['Etas/Eta_', num2str(M), 'L', ...
        num2str(N), 'P_', num2str(c), '.mat'];
    address = [PATH_rawData, filename];
    eta = importdata(address); 
    
    % Run the iterations in MATLAB
    Eps = 1:M;
    Gpq = G(i)*ones(M, M);
    Jpq = zeros(M,M);
    %u = zeros(M*(M-1)/2, 1);   

    % Random inputs
%     Jpq = rand(M, M); Jpq = (Jpq + Jpq')/2; Jpq = Jpq - diag(Jpq).*eye(M);
%     u = rand(M*(M-1)/2, 1)*1e-1;   
    
    % Stoping criteria
    StepSize = 1; 
    old_norm = 0; 
    Iter_count = 1;

%     [CTEnergy, R_mu, Jac] = CanonicalTransformation (...
%         [M, N], Eps, Jpq, Gpq, z02, z04, z06, eta, u);
    
    Norm_R = 1;
    while (StepSize > stopTol && Norm_R > stopTol )
       
        % Compute the energy, the residuals, and the Jacobian:
%         [CTEnergy, R_mu, Jac] = CanonicalTransformation (...
%             [M, N], Eps, Jpq, Gpq, z02, z04, z06, eta, u);
        [CTEnergy, R_mu, Jac] = CanonicalTransformation (...
            [M, N], Eps, Jpq, Gpq, z02, z04, eta, u);
        
        % level-shifting 
        R_mu = R_mu + lambda * u;
        Jac = Jac + lambda * eye(M*(M-1)/2);

%        % Compute the energy        
%         [CTEnergy, Eps, Gpq]= Energy_CT(...
%             1:M, G(i)*ones(M, M), z02, z04, z06, eta, u);
%         
%         % Compute the residuals       
%         R_mu = Residuals_CT(...
%             1:M, G(i)*ones(M, M), z02, z04, z06, eta, u);                  
%         
%         % Compute the Jacobian
%         Jac = Jacobian_CT(...
%             Eps, Gpq, z02, z04, z06, eta, u); 
              
        % Display the outputs of the current iteration:
        Norm_R = norm(R_mu, p);
        Norm_u = norm(u, p);
        %disp([c, Norm_R, Norm_u, CTEnergy])   
        disp([ 'G/Gc = ', c_Gc, '   ', ...
               'Res. norm = ', num2str(Norm_R, display_precision), '   ',...
               'Amp. norm = ', num2str(Norm_u), '   ',...
               'Energy = ', num2str(CTEnergy, display_precision)
            ])        
       
        % Solve the equations using Moore-Penrose Pseudoinverse 
%         LargestSigma = svds(Jac, 1);
%         del_u = pinv(Jac, pinv_tol*LargestSigma)*(-R_mu);
        del_u  = Jac\(-R_mu);
        
        % Update the solution:
        u = u + del_u;    
        
        % Check the stoping criterion
        if Iter_count == 1
            old_norm = Norm_R;
        else 
            New_norm = Norm_R;
            StepSize = abs( (New_norm - old_norm)/old_norm );
            old_norm = New_norm;            
        end 
        Iter_count = Iter_count + 1;
    end 
    
    %Insert a newline once the convergence is reached
    disp(newline)
    
    % Save the results in the memory
    Energy(i)           = CTEnergy; 
    Amplitudes(:,i)     = u;
    Res_norm(i)         = Norm_R;
    Amp_norm(i)         = Norm_u;   
    Total_iterations(i) = Iter_count;
    
end
time = toc ;

%% Save the results in the hard-drive
SaveWorkspace;

%% Make plots 
Plot_driver;